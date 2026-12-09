/*
* panodisplay.C
* Displays images of simulated air showers taken by an array of PANOSETI telescopes 
* 
* This macro is a work of simulation. Any resemblance to analysis packages,
* living or dead, is purely coincidence.
*
* Author: Nik Korzoun
*/

#include "TCanvas.h"
#include "TColor.h"
#include "TEllipse.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH2.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TMultiGraph.h"
#include "TRandom3.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TTree.h"
#include "Math/Vector3D.h"
#include "Math/Rotation3D.h"
#include "Math/RotationX.h"
#include "Math/RotationZ.h"
#include <limits>
#include <cmath>
#include "iostream"
#include "fstream"
#include <array>
#include <sstream>
#include <map>
#include <set>
/* dmod(A,B) - A modulo B (double) */
// from VASlamac.h
#define dmod(A,B) ((B)!=0.0?((A)*(B)>0.0?(A)-(B)*floor((A)/(B))\
							 :(A)+(B)*floor(-(A)/(B))):(A))

// Random seed
int seed = 200;
TRandom3 *r = new TRandom3(seed);
bool gAddNSB = true;
bool gGaussianOnlyNoise = true;
// Set to true to use ray tracing with thin Fresnel lens model, false to use Gaussian approximation
const bool kUseRayTrace = true;
// Root file
TFile *f;
TTree *t;
int Ntel;

// Fixed telescope pointing (GrOptics definition)
float fTel_Zenith = 20;
float fTel_Azimuth = 0;

// Magnetic Declination in Degrees (unrotate CORSIKA i.e. ARRANG)
// float fMag_Dec = 12.77; // LICK
float fMag_Dec = 11.03;// PALOMAR
// float fMag_Dec = 10.4; // FLWO
//float fMag_Dec = 0;

// Reconstructed params
float fShower_Xoffset = -99999.;
float fShower_Yoffset = -99999.;
float fShower_Az = -99999.;
float fShower_Ze = -99999.;
float fShower_Xcore = -99999.;
float fShower_Ycore = -99999.;
float fShower_stdP = -99999.;
float fShower_Chi2 = -99999.;

// Pixel-dependent photoelectron-to-ADU conversion
// Each physical camera pixel receives one fixed conversion factor
// drawn from Gaussian(mean = 9.8 ADU/p.e., sigma = 1.3 ADU/p.e.).
// The value stays fixed for that pixel for all events and files.

constexpr int kCameraBins = 32;
bool gCapturePixelTruth = false;
bool gTruthValid = false;

std::array<double, kCameraBins*kCameraBins> gTruthPE{};
std::array<double, kCameraBins*kCameraBins> gTruthADU{};
constexpr double kPeToADUMean = 9.8;
constexpr double kPeToADUSigma = 1.3;

constexpr double kTriggerThresholdPE = 6.5;

using PeToADUTable =
    std::array<double, kCameraBins * kCameraBins>;

std::map<int, PeToADUTable> gPeToADUTables;


// Convert ROOT pixel coordinates 1...32, 1...32
// to an array index 0...1023
int getPeToADUTableIndex(int binX, int binY)
{
    return (binY - 1) * kCameraBins + (binX - 1);
}


// Generate the complete 32 x 32 conversion table once
// for a telescope.
void initialisePeToADUTable(int telNumber)
{
    // Do nothing if this telescope already has a table
    if(gPeToADUTables.count(telNumber) != 0){
        return;
    }

    PeToADUTable table{};

    // Fixed telescope-dependent seed:
    // reproducible, but different for each telescope.
    TRandom3 gainRandom(24680 + 1000 * telNumber);

    for(int binX = 1; binX <= kCameraBins; binX++){
        for(int binY = 1; binY <= kCameraBins; binY++){

            double gain = -1.0;

            // Avoid nonphysical zero or negative conversion values
            while(gain <= 0.0){
                gain = gainRandom.Gaus(
                    kPeToADUMean,
                    kPeToADUSigma
                );
            }

            int index =
                getPeToADUTableIndex(binX, binY);

            table[index] = gain;
        }
    }

    gPeToADUTables[telNumber] = table;
}


// Return the fixed conversion factor for one physical pixel
double getPixelPeToADU(
    int telNumber,
    int binX,
    int binY
)
{
    initialisePeToADUTable(telNumber);

    int index =
        getPeToADUTableIndex(binX, binY);

    return gPeToADUTables[telNumber][index];
}


// Convert an image from photoelectrons to ADU using the
// fixed pixel-by-pixel conversion table.
void convertPhotoelectronsToADU(
    TH2D* image,
    int telNumber
)
{
    for(int binX = 1;
        binX <= image->GetNbinsX();
        binX++){

        for(int binY = 1;
            binY <= image->GetNbinsY();
            binY++){

            int bin =
                image->GetBin(binX, binY);

            double chargePE =
                image->GetBinContent(bin);

            double pixelPeToADU =
                getPixelPeToADU(
                    telNumber,
                    binX,
                    binY
                );

            image->SetBinContent(
                bin,
                chargePE * pixelPeToADU
            );
        }
    }
}


// Apply the original two-pixel quadrant trigger,
// but use each pixel's own ADU/p.e. conversion factor.
bool passesTwoPixelTrigger(
    TH2D* image,
    int telNumber
)
{
    int npixtrigq1 = 0;
    int npixtrigq2 = 0;
    int npixtrigq3 = 0;
    int npixtrigq4 = 0;

    for(int binX = 1;
        binX <= kCameraBins;
        binX++){

        for(int binY = 1;
            binY <= kCameraBins;
            binY++){

            double pixelPeToADU =
                getPixelPeToADU(
                    telNumber,
                    binX,
                    binY
                );

            double triggerThresholdADU =
                kTriggerThresholdPE *
                pixelPeToADU;

            double chargeADU =
                image->GetBinContent(
                    binX,
                    binY
                );

            if(chargeADU > triggerThresholdADU){

                if(binX <= 16 && binY <= 16){
                    npixtrigq1++;
                }
                else if(binX >= 17 && binY <= 16){
                    npixtrigq2++;
                }
                else if(binX <= 16 && binY >= 17){
                    npixtrigq3++;
                }
                else{
                    npixtrigq4++;
                }
            }
        }
    }

    return (
        npixtrigq1 >= 2 ||
        npixtrigq2 >= 2 ||
        npixtrigq3 >= 2 ||
        npixtrigq4 >= 2
    );
}
// Global cleaning thresholds for threshold scan
double gImageThreshold  = 4.0;
double gBorderThreshold = 2.0;
bool gApplyCleaning = true;
bool gDrawImages = false;  

void setCleaningThresholds(double imageThr, double borderThr)
{
    gImageThreshold  = imageThr;
    gBorderThreshold = borderThr;
}

/*
* Read root file for displaying images
*/
void readFile(std::string rootfile){

    // load tree
    f = new TFile(rootfile.c_str());
    t = (TTree *)f->Get("tcors");

    // find number of telescopes
    t->Draw("telNumber","","goff");
    Ntel = t->GetV1()[0];
}

//! reduce large angle to intervall 0, 2*pi
// stolen from GM, corsikaIOreader
double redang( double iangle )
{
    if( iangle >= 0 )
    {
        iangle = iangle - int( iangle / ( 2. * M_PI ) ) * 2. * M_PI;
    }
    else
    {
        iangle = 2. * M_PI + iangle + int( iangle / ( 2. * M_PI ) ) * 2. * M_PI;
    }
    
    return iangle;
}

/*
 * Randomly spread arrival direction of photons to simulate PANOSETI PSF
*/
// ============================================================================
// PANOSETI Thin Lens Optical Model Parameters & Tables
// ============================================================================

const double kOpticsF = 60.78;         // Focal length (cm)
const double kOpticsD = 46.09;         // Aperture diameter (cm)
const double kOpticsR = 23.045;        // Aperture radius (cm)
const double kOpticsRoughness = 0.0;   // Lens surface roughness (cm), 0 = disabled
const double kSigmaScattering = kOpticsRoughness/kOpticsF;

// Fresnel polynomial sag coefficients: y = sum(a_k * rho^(2k))
const double kPolyCoeffs[11] = {
    0.00000000000000000e+00, // a0
    1.70651353139298460e-02, // a1
    -3.53352632884415423e-06, // a2
    9.57163484153624398e-10, // a3
    3.55711029991929572e-13, // a4
    -1.12361085705273497e-15, // a5
    1.96912674836582728e-19, // a6
    9.79010455872597239e-22, // a7
    3.32575748290361466e-25, // a8
    -6.27878102919874693e-28, // a9
    -7.74304624855183072e-31  // a10
};

// Inverse CDF of photon energy (eV) for Cherenkov spectrum folded with full PDE
// (Atmospheric transmission at alt=10km, zn=30deg * PMMA transmission * SiPM PDE).
// Zero-tail trimmed to physical detection window [1.305 eV, 3.647 eV] (~340 to 950 nm, 201 points).
const int kNumUGrid = 201;
const double kInvCDFEnergy[201] = {
    1.305097, 1.405120, 1.449981, 1.486680, 1.519204,
    1.547630, 1.573380, 1.596913, 1.619006, 1.642698,
    1.661821, 1.680094, 1.697955, 1.715681, 1.732686,
    1.748250, 1.763344, 1.778084, 1.792426, 1.806646,
    1.819888, 1.832719, 1.845235, 1.857458, 1.869423,
    1.881172, 1.892775, 1.904193, 1.915422, 1.926377,
    1.937024, 1.947466, 1.957723, 1.967757, 1.977610,
    1.987181, 1.996568, 2.005831, 2.014978, 2.024016,
    2.032950, 2.041785, 2.050527, 2.059185, 2.067772,
    2.076315, 2.084811, 2.093248, 2.101612, 2.109908,
    2.117991, 2.125959, 2.133850, 2.141674, 2.149439,
    2.157156, 2.164818, 2.172418, 2.179967, 2.187447,
    2.194839, 2.202173, 2.209452, 2.216678, 2.223854,
    2.230979, 2.238057, 2.245086, 2.252068, 2.259010,
    2.265911, 2.272772, 2.279595, 2.286380, 2.293128,
    2.299846, 2.306532, 2.313189, 2.319814, 2.326411,
    2.332977, 2.339517, 2.346026, 2.352510, 2.358970,
    2.365408, 2.371824, 2.378220, 2.384596, 2.390950,
    2.397286, 2.403601, 2.409896, 2.416173, 2.422430,
    2.428669, 2.434889, 2.441093, 2.447280, 2.453458,
    2.459628, 2.465787, 2.471937, 2.478078, 2.484211,
    2.490338, 2.496462, 2.502582, 2.508699, 2.514813,
    2.520924, 2.527031, 2.533136, 2.539237, 2.545336,
    2.551432, 2.557525, 2.563617, 2.569710, 2.575803,
    2.581896, 2.587990, 2.594085, 2.600179, 2.606274,
    2.612370, 2.618466, 2.624564, 2.630663, 2.636764,
    2.642866, 2.648969, 2.655074, 2.661182, 2.667294,
    2.673412, 2.679535, 2.685663, 2.691795, 2.697935,
    2.704084, 2.710244, 2.716415, 2.722597, 2.728793,
    2.735005, 2.741233, 2.747478, 2.753740, 2.760019,
    2.766316, 2.772630, 2.778961, 2.785310, 2.791677,
    2.798063, 2.804472, 2.810905, 2.817363, 2.823845,
    2.830353, 2.836886, 2.843450, 2.850046, 2.856676,
    2.863339, 2.870040, 2.876786, 2.883577, 2.890412,
    2.897305, 2.904265, 2.911298, 2.918407, 2.925599,
    2.932890, 2.940294, 2.947809, 2.955475, 2.963291,
    2.971274, 2.979451, 2.987828, 2.996470, 3.005357,
    3.014575, 3.024096, 3.034036, 3.044433, 3.055327,
    3.066807, 3.078999, 3.092001, 3.106080, 3.121486,
    3.138554, 3.158061, 3.181192, 3.210602, 3.254194,
    3.646594
};

// Refractive index table for PMMA vs photon energy (1.0 to 6.0 eV, 51 points, step 0.1 eV)
const double kRefractiveIndexEMin = 1.00;
const double kRefractiveIndexEMax = 6.00;
const int kNumRefractiveIndexGrid = 51;
const double kRefractiveIndexGrid[51] = {
    1.466383, 1.467147, 1.467994, 1.468914, 1.469911, 1.470988, 1.472144, 1.473380,
    1.474700, 1.476102, 1.477590, 1.479164, 1.480827, 1.482580, 1.484426, 1.486365,
    1.488401, 1.490535, 1.492770, 1.495111, 1.497558, 1.500117, 1.502792, 1.505586,
    1.508467, 1.511482, 1.514626, 1.517903, 1.521315, 1.524868, 1.528565, 1.532412,
    1.536416, 1.540581, 1.544915, 1.549424, 1.554115, 1.558997, 1.564076, 1.569360,
    1.574865, 1.580594, 1.586560, 1.592774, 1.599251, 1.606005, 1.613040, 1.620392,
    1.628056, 1.636061, 1.644431
};

// Sample photon energy from precomputed inverse CDF
double sample_photon_energy() {
    double u = r->Rndm();
    double idx_d = u * (kNumUGrid - 1);
    int idx = (int)idx_d;
    if (idx >= kNumUGrid - 1) return kInvCDFEnergy[kNumUGrid - 1];
    if (idx < 0) return kInvCDFEnergy[0];
    double frac = idx_d - idx;
    return kInvCDFEnergy[idx] * (1.0 - frac) + kInvCDFEnergy[idx + 1] * frac;
}

// Get PMMA refractive index for a given energy (eV)
double get_refractive_index(double energy_eV) {
    if (energy_eV <= kRefractiveIndexEMin) return kRefractiveIndexGrid[0];
    if (energy_eV >= kRefractiveIndexEMax) return kRefractiveIndexGrid[kNumRefractiveIndexGrid - 1];
    double frac_idx = (energy_eV - kRefractiveIndexEMin) / (kRefractiveIndexEMax - kRefractiveIndexEMin) * (kNumRefractiveIndexGrid - 1);
    int idx = (int)frac_idx;
    double frac = frac_idx - idx;
    return kRefractiveIndexGrid[idx] * (1.0 - frac) + kRefractiveIndexGrid[idx + 1] * frac;
}

/*
 * Trace a photon through the PANOSETI Fresnel thin-lens optical model:
 * - Samples photon energy according to Cherenkov spectrum * atmosphere * PMMA * SiPM PDE
 * - Evaluates PMMA dispersion n(E)
 * - Uniformly samples entrance pupil impact position on circular aperture (diameter D = 46.09 cm)
 * - Refracts into lens at entry plane y = 0
 * - Refracts out of lens with normal defined by aspheric polynomial surface y = P(rho^2)
 * - Applies surface micro-roughness scattering if kOpticsRoughness > 0
 * - Propagates to focal plane at y = -F (F = 60.78 cm)
 *
 * Args:
 *   imgX_deg, imgY_deg: Incident photon direction in telescope frame (in degrees)
 * Returns:
 *   std::tuple<double, double>: Focal plane position converted back to angular degrees on sky
 */
std::tuple<double, double> sample_and_trace_photon(double imgX_deg, double imgY_deg) {
    const double nan = std::numeric_limits<double>::quiet_NaN();

    // Direction cosines in lens frame (optical axis is -Y, X is horizontal, Z is vertical)
    double tx = TMath::DegToRad() * imgX_deg;
    double tz = TMath::DegToRad() * imgY_deg;
    double dx = tx;
    double dz = tz;
    double dy = -1.0;
    double norm = sqrt(dx*dx + dy*dy + dz*dz);
    dx /= norm; dy /= norm; dz /= norm;

    // Sample photon energy and corresponding PMMA refractive index
    double energy = sample_photon_energy();
    double n_pmma = get_refractive_index(energy);

    // Uniformly sample entrance pupil disk (radius = D/2)
    double u1 = r->Rndm();
    double u2 = r->Rndm();
    double rad = kOpticsR * sqrt(u1);
    double phi = 2.0 * M_PI * u2;
    double x0 = rad * cos(phi);
    double z0 = rad * sin(phi);

    // 1. Refract into lens at y=0 (normal = (0, 1, 0))
    double cos_i = -dy; // since normal is (0, 1, 0)
    double n_ratio1 = 1.0 / n_pmma;
    double sin2_t1 = n_ratio1 * n_ratio1 * (1.0 - cos_i * cos_i);
    if (sin2_t1 > 1.0) {
        return std::make_tuple(nan, nan); // Total internal reflection fallback
    }
    double cos_t1 = sqrt(1.0 - sin2_t1);
    double lx = n_ratio1 * dx;
    double ly = n_ratio1 * dy + (n_ratio1 * cos_i - cos_t1);
    double lz = n_ratio1 * dz;
    double lnorm = sqrt(lx*lx + ly*ly + lz*lz);
    lx /= lnorm; ly /= lnorm; lz /= lnorm;

    // 2. Refract out of lens at aspheric polynomial surface y = P(rho^2)
    double rho2 = x0*x0 + z0*z0;
    double dp_du = 0.0;
    double rho2_pow = 1.0;
    for (int k = 1; k < 11; k++) {
        dp_du += k * kPolyCoeffs[k] * rho2_pow;
        rho2_pow *= rho2;
    }

    // Surface outward normal: N = (-2*x0*dp_du, 1, -2*z0*dp_du)
    double nx = -2.0 * dp_du * x0;
    double ny = 1.0;
    double nz = -2.0 * dp_du * z0;
    double nnorm = sqrt(nx*nx + ny*ny + nz*nz);
    nx /= nnorm; ny /= nnorm; nz /= nnorm;

    double cos_i2 = -(lx*nx + ly*ny + lz*nz);
    if (cos_i2 < 0) {
        nx = -nx; ny = -ny; nz = -nz;
        cos_i2 = -cos_i2;
    }
    double n_ratio2 = n_pmma;
    double sin2_t2 = n_ratio2 * n_ratio2 * (1.0 - cos_i2 * cos_i2);
    if (sin2_t2 > 1.0) {
        return std::make_tuple(nan, nan); // Total internal reflection fallback
    }
    double cos_t2 = sqrt(1.0 - sin2_t2);
    double ox = n_ratio2 * lx + (n_ratio2 * cos_i2 - cos_t2) * nx;
    double oy = n_ratio2 * ly + (n_ratio2 * cos_i2 - cos_t2) * ny;
    double oz = n_ratio2 * lz + (n_ratio2 * cos_i2 - cos_t2) * nz;
    double onorm = sqrt(ox*ox + oy*oy + oz*oz);
    ox /= onorm; oy /= onorm; oz /= onorm;

    // Surface micro-roughness scattering (Gaussian angular deviation)
    if (kSigmaScattering > 0.0) {
        double theta_scat = kSigmaScattering * sqrt(-2.0 * log(r->Rndm() + 1e-12));
        double phi_scat = 2.0 * M_PI * r->Rndm();

        // Scattered direction in a frame whose y axis is the outgoing ray
        double sin_th = sin(theta_scat);
        double wx = sin_th * cos(phi_scat), wy = cos(theta_scat), wz = sin_th * sin(phi_scat);

        // Rotate that frame's y axis onto (ox, oy, oz)
        double st = sqrt(ox*ox + oz*oz);
        if (st > 1e-12) {
            double cp = ox / st, sp = oz / st;
            double wr =  wx*cp + wz*sp;
            double wt = -wx*sp + wz*cp;
            double nx = wy*ox + wr*oy*cp - wt*sp;
            double ny = wy*oy - wr*st;
            double nz = wy*oz + wr*oy*sp + wt*cp;
            ox = nx; oy = ny; oz = nz;
        } else {                       // ray exactly along -y
            ox = wx; oy = -wy; oz = wz;
        }
    }

    // 3. Propagate to focal plane at y = -F
    if (oy >= 0.0) {
        return std::make_tuple(nan, nan); // Propagating away from focal plane
    }
    double s = -kOpticsF / oy;
    double x_fp = x0 + s * ox;
    double z_fp = z0 + s * oz;

    // Convert focal plane displacement (cm) to angular degrees on sky
    double out_x_deg = TMath::RadToDeg() * (x_fp / kOpticsF);
    double out_y_deg = TMath::RadToDeg() * (z_fp / kOpticsF);

    return std::make_tuple(out_x_deg, out_y_deg);
}

/*
 * Randomly spread arrival direction of photons to simulate PANOSETI PSF
*/
std::tuple<double,double> spread_gaussian(double positionX, double positionY){

    // axial separation
    double R = TMath::Hypot(positionX,positionY);

    // apprxoimate PANOSETI PSF per axial separation
    double fwhm = 0.0064*(R*R) + 0.036*R + 0.38; //units of mm
    
    // convert from mm to degrees
    // 3.28mm per pixel, 9.9/32 degrees per pixel
    fwhm = 10*(fwhm/3.28)*(9.9/32);

    // https://en.wikipedia.org/wiki/Full_width_at_half_maximum
    double sigma = fwhm/2.355;

    return std::make_tuple(r->Gaus(positionX, sigma),r->Gaus(positionY, sigma));
}

// Retain spread() as an alias calling sample_and_trace_photon() or spread_gaussian()
std::tuple<double, double> spread(double positionX, double positionY) {
    if (kUseRayTrace) {
        return sample_and_trace_photon(positionX, positionY);
    } else {
        return spread_gaussian(positionX, positionY);
    }   
}


/*
void testspread(double x, double y){
    // histogram
    //TH2D *test = new TH2D("test", "test", 32, -4.95, 4.95, 32, -4.95, 4.95 );
    TH2D *test = new TH2D("test", "test", 600, -4.95, 4.95, 600, -4.95, 4.95 );
    test->SetXTitle( "x" );
    test->SetYTitle( "y" );
    
    // fill image 10000 times
    for(int i=0; i<10000; i++){
        // scatter by PSF
        std::tuple<double,double> coords = spread(x,y);
        double xnew = std::get<0>(coords);
        double ynew = std::get<1>(coords);

        test->Fill(xnew,ynew,petoadu);
        
    }
    test->Draw("COLZ");
    test->ResetStats();
}
*/

/*
* Add night sky background roughly consistent with VERITAS, but scaled down
* to a PANOSETI telescope
*/
TH2D* addNSB(TH2D* image){
    
    // Skip Poisson NSB when using Gaussian-only noise
    if(gGaussianOnlyNoise){
        return image;
    }
    // get telescope size to scale NSB
    t->Draw("telR","","goff");
    //double telrad = t->GetV1()[0];

    int Nbins = image->GetNcells();
    TH2D *newImage = (TH2D*)image->Clone();
    for(int i=1; i<= Nbins ;i++){
		double nsb = (double)r->Poisson(1);
        if(gAddNSB) newImage->AddBinContent(i, nsb);
	}
    image->Delete();
    return newImage;
}

/*
* Add electronic noise to each pixel
*/
TH2D* addElectronics(TH2D* image){

    int Nbins = image->GetNcells();
    TH2D *newImage = (TH2D*)image->Clone();
    for(int i=1; i<= Nbins ;i++){
        //newImage->AddBinContent(i, (int) r->Gaus(0,2.4));// electronics
        newImage->AddBinContent(i, (double)r->Gaus(0,10.0)); // mean of 8, but simulate pedestal subtraction to reduce to 0
	}
    image->Delete();
    return newImage;
}
int countSignalPixels(TH2D* image) {
    int count = 0;

    for(int i = 1; i <= image->GetNbinsX(); i++) {
        for(int j = 1; j <= image->GetNbinsY(); j++) {
            if(image->GetBinContent(i, j) > 0) {
                count++;
            }
        }
    }

    return count;
}
/*
* Compute the fractional area of a square contained within a circle
* Assumes side of square has unit length
* Args:
*   R - radius of the circle
*   cx - x coordinate of the circle's origin
*   cy - y coordinate of the circle's origin
*   sx - x coordinate of the square's origin
*   sy - y coordinate of the square's origin    
*/
double intersectionalArea(int R, int cx, int cy, int sx, int sy){
    double xdiff = abs(sx-cx);
    double ydiff = abs(sy-cy);
    // check if square is fully contained in the circle
    if( pow(xdiff+0.5,2) + pow(ydiff+0.5,2) < R*R ){
        return 1.0;
    // check if square if fully outside the circle
    }else if( pow(xdiff-0.5,2) + pow(ydiff-0.5,2) > R*R ){
        return 0.0;
    // else integrate
    }else{
        //
        // ---- MANUAL INTEGRATION ---- SLOW ----
        //
        //
        /*

        // exploit symmetry to look at top right quartercircle
        if(sx < cx || sy < cy){
            sx = cx + xdiff;
            sy = cy + ydiff;
        }

        // if sx > sy, flip sx,sy so function is integrable
        if(xdiff > ydiff){
            sx = cx + ydiff;
            sy = cy + xdiff;
        }

        // integration bounds of square
        double xi = sx - 0.5;
        double xf = sx + 0.5;
        double yi = sy - 0.5;
        double yf = sy + 0.5;

        // integration bounds of circle
        TF1 circle = TF1("circle", "pow([0]*[0]-(x-[1])*(x-[1]),0.5)+[2]", xi, xf);
        circle.SetParameters(R,cx,cy);

        // draw
        circle.SetMinimum(yi);
        circle.SetMaximum(yf);
        circle.SetFillColor(kRed);
        circle.SetFillStyle(3004);
        //circle.Draw("FC");

        
        // integrate piecewise
        if(circle.Eval(xi) > yf){
            // find intersection point
            double xcrit = circle.GetX(yf);
            return yf*(xcrit-xi) + circle.Integral(xcrit, xf) - yi;
        }else{
            return circle.Integral(xi,xf) - yi;
        }
        */ 

        //
        // ---- LOOKUP INTEGRATION ---- FASTER ----
        // ---- VALID FOR 32x32 CAMERA SUBDIVIDING EACH PIXEL TO 5x5 AND APERTURE RADIUS 2 ----
        //
    
        // only five cases that are not 0,1
        if(xdiff==0 && ydiff==2){
            return 0.478967;
        }else if(xdiff==2 && ydiff==0){
            return 0.478967;
        }else if(xdiff==1 && ydiff==2){
            return 0.198797;
        }else if(xdiff==2 && ydiff==1){
            return 0.198797;
        }else if(xdiff==1 && ydiff==1){
            return 0.984969;
        }else{
            std::cout<<"WARNING: CANNOT FIND INTEGRATION"<<std::endl;
            std::cout<<"xdiff: "<<xdiff<<" ydiff: "<<ydiff<<std::endl;
            return 0;
        }
        
    }
    
}

/*
* Clean image according to ADU thresholds
*/


// Pixel-dependent pedvar model
// Each physical camera pixel receives one fixed pedvar value
// drawn from Gaussian(mean = 7.9 ADU, sigma = 1.56 ADU).

constexpr double kPedvarMean  = 7.9;
constexpr double kPedvarSigma = 1.56;

using PedvarTable =
    std::array<double, kCameraBins * kCameraBins>;

std::map<int, PedvarTable> gPedvarTables;

void initialisePedvarTable(int telNumber)
{
    // Create the table only once for each telescope
    if(gPedvarTables.count(telNumber) != 0){
        return;
    }

    PedvarTable table{};

    // Fixed/reproducible seed, different for each telescope
    TRandom3 pedvarRandom(13579 + 1000 * telNumber);

    for(int binX = 1; binX <= kCameraBins; binX++){
        for(int binY = 1; binY <= kCameraBins; binY++){

            double pedvar = -1.0;

            while(pedvar <= 0.0){
                pedvar = pedvarRandom.Gaus(
                    kPedvarMean,
                    kPedvarSigma
                );
            }

            int index =
                getPeToADUTableIndex(binX, binY);

            table[index] = pedvar;
        }
    }

    gPedvarTables[telNumber] = table;
}

double getPixelPedvar(
    int telNumber,
    int binX,
    int binY
)
{
    initialisePedvarTable(telNumber);

    int index =
        getPeToADUTableIndex(binX, binY);

    return gPedvarTables[telNumber][index];
}


TH2D* clean(TH2D* image,int telNumber){
    // threshold cleaning for image pixels

    double imageThreshold = gImageThreshold;
    double borderThreshold = gBorderThreshold; 


    int Nbins = image->GetNcells();
    TH2D *newImage = (TH2D*)image->Clone();
    int binsX = newImage->GetNbinsX();
    int binsY = binsX;

    // remove pixels which are below image threshold unless they neighbor a pixel above image threshold and are themselves above border threshold
    std::vector<int> removeMe;
	for(int i=1; i<=binsX; i++){
		for(int j=1; j<=binsY; j++){
            int checkBin = newImage->GetBin(i,j);
            double binSize = newImage->GetBinContent(checkBin);
            double pedvarSize = getPixelPedvar(telNumber, i, j);
            bool remove = true;
            // check if pixel is above image threshold
            if(binSize>=imageThreshold*pedvarSize){
                remove = false;
            // check if pixel is above border threshold
            }else if(binSize>=borderThreshold*pedvarSize){
                // check if a neighbor is above image threshold
                // get neighbors
                for (int p=i-1; p<=i+1; p++){
                    for (int q=j-1; q<=j+1; q++){
                        // do not add central pixel as neighbor
                        if(!(p==i && q==j)){ 
                            // stay in bounds of image
                            if(p>=1 && p<=binsX && q>=1 && q<=binsY){
                                double neighbor = newImage->GetBinContent(newImage->GetBin(p,q));
                                double neighborPedvar = getPixelPedvar(telNumber, p, q);                            
                                // check if pixel borders a pixel above image threshold)
                                if (neighbor >= imageThreshold*neighborPedvar){
                                    remove = false;
                                } // else it gets removed
                            }
                        }
                    }    
                }
            }// else it gets removed

            // remove pixels
            if(remove){
                removeMe.push_back(checkBin);
            }
        }
    }
    // remove pixels which fail threshold check
    for(int i=0; i<(int)removeMe.size(); i++){
        newImage->SetBinContent(removeMe[i], 0);
    }
    
    // check for isolated pixels and small islands with border pixels
    removeMe.clear();
    for(int i=1; i<=binsX; i++){
		for(int j=1; j<=binsY; j++){
            int checkBin = newImage->GetBin(i,j);
            double binSize = newImage->GetBinContent(checkBin);
            double pedvarSize = getPixelPedvar(telNumber, i, j);
            // make sure pixel has p.e. before checking to remove
            if(binSize!=0){
                int neighborCount = 0;
                int neighborBin = -1;
                // count neighbors
                for (int p=i-1; p<=i+1; p++){
                    for (int q=j-1; q<=j+1; q++){
                        // do not add central pixel as neighbor
                        if(!(p==i && q==j)){ 
                            // stay in bounds of image
                            if(p>=1 && p<=binsX && q>=1 && q<=binsY){
                                // find a neighbor with pixels in it
                                if(newImage->GetBinContent(newImage->GetBin(p,q)) != 0){
                                    neighborCount++;
                                    neighborBin = newImage->GetBin(p,q);
                                }
                            }
                        }
                    }    
                }
                
                // remove isolated pixels
                if(neighborCount == 0){
                    removeMe.push_back(checkBin);
                }
                // remove 2-pixel islands if this pixel or its neighbor is a border pixel
                else if(neighborCount == 1){
                    bool isBorderPixel = (binSize < imageThreshold*pedvarSize);
                    if(isBorderPixel){
                        removeMe.push_back(checkBin);
                        removeMe.push_back(neighborBin);
                    }
                }
            }
        }
    }
    // remove pixels which are isolated or small islands with border pixels
    for(int i=0; i<(int)removeMe.size(); i++){
        newImage->SetBinContent(removeMe[i], 0);
    }

    image->Delete();
    return newImage;
}


/*
* Attempt image parameterization
* returns tuple which stores
* meanx, sigmax, meany, sigmay, angle, size, length, width
*/

std::tuple<double, double, double, double, double, double, double, double, double, double, double, double> parameterize(TH2D* image){
	//	Begin moment analysis

	double sumsig = 0;
	double sumxsig = 0;
	double sumysig = 0;
	double sumx2sig = 0;
	double sumy2sig = 0;
	double sumxysig = 0;
	double sumx3sig = 0;
	double sumy3sig = 0;
	double sumx2ysig = 0;
	double sumxy2sig = 0;

	double xmean = 0;
	double ymean = 0;
	double x2mean = 0;
	double y2mean = 0;
	double xymean = 0;
	double x3mean = 0;
	double y3mean = 0;
	double x2ymean = 0;
	double xy2mean = 0;

	// loop over all pixels
    int bins = image->GetNbinsX();
	for(int j=1; j<=bins; j++){
		for(int k=1; k<=bins; k++){

			double xi = image->GetXaxis()->GetBinCenter(j);
			double yi = image->GetYaxis()->GetBinCenter(k);

			const double si = image->GetBinContent(image->GetBin(j,k));
			sumsig+=si;

			const double sixi = si * xi;
			const double siyi = si * yi;

			sumxsig += sixi;
			sumysig += siyi;

			const double sixi2 = sixi * xi;
			const double siyi2 = siyi * yi;
			const double sixiyi = sixi * yi;

			sumx2sig += sixi2;
			sumy2sig += siyi2;
			sumxysig += sixiyi;

			sumx3sig += sixi2 * xi;
			sumy3sig += siyi2 * yi;
			sumx2ysig += sixi2 * yi;
			sumxy2sig += siyi2 * xi;
		}
	}

	// image parameter calculations
	if(sumsig > 0. ){
		xmean = sumxsig / sumsig;
		ymean = sumysig / sumsig;
		x2mean = sumx2sig / sumsig;
		y2mean = sumy2sig / sumsig;
		xymean = sumxysig / sumsig;
		x3mean = sumx3sig / sumsig;
		y3mean = sumy3sig / sumsig;
		x2ymean = sumx2ysig / sumsig;
		xy2mean = sumxy2sig / sumsig;
	}
	double xmean2 = xmean * xmean;
	double ymean2 = ymean * ymean;
	double meanxy = xmean * ymean;

	double sdevx2 = x2mean - xmean2;
	double sdevy2 = y2mean - ymean2;
	double sdevxy = xymean - meanxy;
	double sdevx3 = x3mean - 3.0*xmean*x2mean + 2.0*xmean*xmean2;
	double sdevy3 = y3mean - 3.0*ymean*y2mean + 2.0*ymean*ymean2;
	double sdevx2y = x2ymean - 2.0*xymean*xmean + 2.0*xmean2*ymean - x2mean*ymean;
	double sdevxy2 = xy2mean - 2.0*xymean*ymean + 2.0*xmean*ymean2 - xmean*y2mean;

	//Table 6 - Fegan, David J. (1997)
	double d = sdevy2 - sdevx2;
	double z = sqrt(d*d + 4.0*sdevxy*sdevxy);
	double u = 1.0 + d/z;
	double v = 2.0-u;
	double w = sqrt( (y2mean-x2mean)*(y2mean-x2mean) * 4.0*xymean*xymean );

    double dist = sqrt(xmean2 + ymean2); 
	double azwidth = sqrt( (xmean2*y2mean - 2.0*xmean*ymean*xymean + x2mean*ymean2) / (dist*dist) );
	double akwidth = sqrt( (x2mean + y2mean - w)/2.0 );

    // parameterize orientation
    double ac = (d+z)*ymean + 2.0*sdevxy*xmean;
	double bc = 2.0*sdevxy*ymean - (d-z)*xmean;
	double cc = sqrt(ac*ac + bc*bc);
	double cosphi = bc/cc;
	double sinphi = ac/cc;
    double tanphi = ((d+z)*ymean + 2.0*sdevxy*xmean) / (2.0*sdevxy*ymean - (d-z)*xmean);

	double phi = atan(tanphi);
    phi = redang(phi);

    double length = sqrt( (sdevx2 + sdevy2 + z)/2.0 );
	double width = sqrt( (sdevx2 + sdevy2 - z)/2.0 );
    double miss = fabs(-sinphi *xmean + cosphi*ymean);
    if(miss > dist){
        miss = dist; // weird rounding error
    }
	double sinalpha = miss/dist;
    double alpha = fabs(TMath::RadToDeg() * asin(sinalpha));

    phi = fabs(TMath::RadToDeg()*phi);
    return std::make_tuple(xmean, sqrt(sdevx2), ymean, sqrt(sdevy2), phi, sumsig, length, width, miss, dist, azwidth, alpha);
}

/*
* Print some useful information about the shower
*/
TString showerInfo(int eventNumber){

    if(!f){
        std::cout<< "error reading file, try readFile(\"rootfile.root\")" <<std::endl;
        return nullptr;
    }
    if(!t){
        std::cout<<"error reading tree"<<std::endl;
        return nullptr;
    }

    auto condition = Form("eventNumber==%d", eventNumber);
    t->Draw("energy:az:ze",condition,"goff");
    double energy = t->GetV1()[0];
    // double az = t->GetV2()[0];
    //CORSIKA to GrOptics
    // az=TMath::RadToDeg()*redang(M_PI - redang(TMath::DegToRad()*az - M_PI));
    // az=az + fMag_Dec; // unrotate array to correct for magnetic declination, ARRANG
    // double ze = t->GetV3()[0];
    double az = fTel_Azimuth;
    double ze = fTel_Zenith;

    t->Draw("xCore:yCore",condition,"goff");
    // CORSIKA to GrOptics
    double xCore = -1*t->GetV2()[0];
    double yCore = t->GetV1()[0];


    TString info = Form(
        "=======================\n"
        "EVENT:\t\t%d\n"
        "ENERGY:\t\t%.2f GeV\n"
        "AZIMUTH:\t\t%.2f degrees\n"
        "ZENITH:\t\t%.2f degrees\n"
        "CORE LOCATION:\t%.2f m\t%.2f m\n",
        eventNumber, energy, az, ze, xCore, yCore);

    return info;
}

/*
* Draw a map of telescope and shower core positions
*/
TMultiGraph* eventMap(int eventNumber){

    if(!f){
        std::cout<< "error reading file, try readFile(\"rootfile.root\")" <<std::endl;
        return nullptr;
    }
    if(!t){
        std::cout<<"error reading tree"<<std::endl;
        return nullptr;
    }

    // read event data
    auto condition = Form("eventNumber==%d", eventNumber);
    t->Draw("telXpos:telYpos:xCore:yCore",condition,"goff");

    TMultiGraph* map = new TMultiGraph();
    TGraph* telescopes = new TGraph(Ntel);
    TGraph* shower = new TGraph(1);
    map->SetTitle("Event Map");

    // fill telescope positions
    TLatex *l1;
    TLatex *l2;
    telescopes->SetMarkerStyle(20);
    telescopes->SetMarkerSize(3);
    for(int i=0;i<Ntel;i++){

        // corsika X is North and Y is West
        // here we want to plot Y-North and X-East
        double x = -1*t->GetV2()[i];
        double y = t->GetV1()[i];
        telescopes->SetPoint(i,x,y);

        // label point
        l1 = new TLatex(x-30*cos(atan2(y,x)),y-30*sin(atan2(y,x)),Form("T%d",i+1));
        l1->SetTextSize(0.025);
        l1->SetTextFont(42);
        l1->SetTextAlign(21);
        /*l2 = new TLatex(x,y-75,Form("(%.2f,%.2f)",x,y));
        l2->SetTextSize(0.025);
        l2->SetTextFont(42);
        l2->SetTextAlign(21);*/

        telescopes->GetListOfFunctions()->Add(l1);
        //telescopes->GetListOfFunctions()->Add(l2);
        
    }
    // shower position
    //shower->SetMarkerStyle(5);
    //shower->SetMarkerSize(3);
    shower->SetMarkerStyle(47);
    shower->SetMarkerColor(kRed);
    // CORSIKA to GrOptics
    double x = -1*t->GetV4()[0];
    double y = t->GetV3()[0];
    shower->SetPoint(0,x,y);

    // label point
    /*
    l1= new TLatex(x,y-50,"shower core");
    l1->SetTextSize(0.025);
    l1->SetTextFont(42);
    l1->SetTextAlign(21);
    l2 = new TLatex(x,y-75,Form("(%.2f,%.2f)",x,y));
    l2->SetTextSize(0.025);
    l2->SetTextFont(42);
    l2->SetTextAlign(21);

    shower->GetListOfFunctions()->Add(l1);
    shower->GetListOfFunctions()->Add(l2);
    */
   
    // add to multigraph
    map->Add(telescopes);
    map->Add(shower);
    map->GetXaxis()->SetTitle( "E (m)" );
    map->GetYaxis()->SetTitle( "N (m)" );

    return map;
}
double slaDranrm( double angle )
/*
 **  - - - - - - - - - -
 **   s l a D r a n r m
 **  - - - - - - - - - -
 **
 **  Normalize angle into range 0-2 pi.
 **
 **  (double precision)
 **
 **  Given:
 **     angle     double      the angle in radians
 **
 **  The result is angle expressed in the range 0-2 pi (double).
 **
 **  Defined in slamac.h:  D2PI, dmod
 **
 **  Last revision:   19 March 1996
 **
 **  Copyright P.T.Wallace.  All rights reserved.
 */
{
	double w;
	
	w = dmod( angle, 6.2831853071795864769252867665590057683943387987502 ); // 2pi - D2PI - from VASlamac.h
	return ( w >= 0.0 ) ? w : w + 6.2831853071795864769252867665590057683943387987502; // 2pi - D2PI - from VASlamac.h
}

void slaDtp2s( double xi, double eta, double raz, double decz,
			   double* ra, double* dec )
/*
 **  - - - - - - - - -
 **   s l a D t p 2 s
 **  - - - - - - - - -
 **
 **  Transform tangent plane coordinates into spherical.
 **
 **  (double precision)
 **
 **  Given:
 **     xi,eta      double   tangent plane rectangular coordinates
 **                          (xi and eta are equivalent to VERITAS's
 **                          derotated camera coordinates Xderot
 **                          and Yderot, NOT the tangent plane RA/Dec,
 **                          (e.g. Xderot + wobbleWest + TargetRA))
 **     raz,decz    double   spherical coordinates of tangent point
 **
 **  Returned:
 **     *ra,*dec    double   spherical coordinates (0-2pi,+/-pi/2)
 **
 **  Called:  slaDranrm
 **
 **  Last revision:   3 June 1995
 **
 **  Copyright P.T.Wallace.  All rights reserved.
 */
{
	double sdecz, cdecz, denom;
	
	sdecz = sin( decz );
	cdecz = cos( decz );
	denom = cdecz - eta * sdecz;
	*ra = slaDranrm( atan2( xi, denom ) + raz );
	*dec = atan2( sdecz + eta * cdecz, sqrt( xi * xi + denom * denom ) );
}

/*
    "borrowed" from eventDisplay
    VSimpleStereoReconstructor.cpp
      
    reconstruction of shower direction
    Hofmann et al 1999, Method 1 (HEGRA method)
    shower direction by intersection of image axes
    shower core by intersection of lines connecting reconstruced shower
    direction and image centroids
    corresponds to rcs_method4 in VArrayAnalyzer
*/
bool reconstruct_direction( unsigned int i_ntel,
        double fTelElevation,
        double fTelAzimuth,
		double* img_size,
		double* img_cen_x,
		double* img_cen_y,
		double* img_phi,
		double* img_length,
		double* img_width)
{
	
	// make sure that all data arrays exist
	if( !img_size || !img_cen_x || !img_cen_y
			|| !img_phi || !img_width || !img_length)
	{
		//std::cout << "Missing data: cannot reconstruct event."<<std::endl;
		return false;
	}
	
	float xs = 0.;
	float ys = 0.;
	
	// fill data std::vectors for direction reconstruction
	std::vector< float > m;
	std::vector< float > x;
	std::vector< float > y;
	std::vector< float > s;
	std::vector< float > l;
	for( unsigned int i = 0; i < i_ntel; i++ )
	{
        // length == length and width == width protect against negative estimators of the variance - NK
		if( img_size[i] > 0. && img_length[i] == img_length[i] && img_width[i] == img_width[i]) 
		{
			s.push_back( img_size[i] );
			x.push_back( img_cen_x[i] );
			y.push_back( img_cen_y[i] );
			// in VArrayAnalyzer, we do a recalculatePhi. Is this needed (for LL)?
			// (not needed, but there will be a very small (<1.e-5) number of showers
			// with different phi values (missing accuracy in conversion from float
			// to double)
			if( cos(img_phi[i]) != 0. )
			{
				m.push_back( sin(img_phi[i]) / cos(img_phi[i]) );
			}
			else
			{
				m.push_back( 1.e9 );
			}
			if( img_length[i] > 0. )
			{
				l.push_back( img_width[i] / img_length[i] );
			}
			else
			{
				l.push_back( 1. );
			}
		}
	}
	// are there enough images the run an array analysis
	if( s.size() < 2 )
	{
		//std::cout << "Not enough images for reconstruction."<<std::endl;
		return false;
	}
	
	// don't do anything if angle between image axis is too small (for 2 images only)
    float fiangdiff;
	if( s.size() == 2 )
	{
		fiangdiff = -1.*fabs( atan( m[0] ) - atan( m[1] ) ) * TMath::RadToDeg();
	}
	else
	{
		fiangdiff = 0.;
	}
	
	///////////////////////////////
	// direction reconstruction
	////////////////////////////////////////////////
	// Hofmann et al 1999, Method 1 (HEGRA method)
	// (modified weights)
	
	float itotweight = 0.;
	float iweight = 1.;
	float ixs = 0.;
	float iys = 0.;
	float iangdiff = 0.;
	float b1 = 0.;
	float b2 = 0.;
	std::vector< float > v_xs;
	std::vector< float > v_ys;
	float fmean_iangdiff = 0.;
	float fmean_iangdiffN = 0.;
	
	for( unsigned int ii = 0; ii < m.size(); ii++ )
	{
		for( unsigned int jj = 1; jj < m.size(); jj++ )
		{
			if( ii >= jj )
			{
				continue;
			}
			
			// check minimum angle between image lines; ignore if too small

			iangdiff = fabs( atan( m[jj] ) - atan( m[ii] ) );
			if( iangdiff < 0 ||
					fabs( 180. * TMath::DegToRad() - iangdiff ) < 0 )
			{
				continue;
			}
			// mean angle between images
			if( iangdiff < 90. * TMath::DegToRad() )
			{
				fmean_iangdiff += iangdiff * TMath::RadToDeg();
			}
			else
			{
				fmean_iangdiff += ( 180. - iangdiff * TMath::RadToDeg() );
			}
			fmean_iangdiffN++;
			
			// weight is sin of angle between image lines
			iangdiff = fabs( sin( fabs( atan( m[jj] ) - atan( m[ii] ) ) ) );
			
			b1 = y[ii] - m[ii] * x[ii];
			b2 = y[jj] - m[jj] * x[jj];
			
			// line intersection
			if( m[ii] != m[jj] )
			{
				xs = ( b2 - b1 )  / ( m[ii] - m[jj] );
			}
			else
			{
				xs = 0.;
			}
			ys = m[ii] * xs + b1;

			iweight  = 1. / ( 1. / s[ii] + 1. / s[jj] ); // weight 1: size of images
			iweight *= ( 1. - l[ii] ) * ( 1. - l[jj] ); // weight 2: elongation of images (width/length)
			iweight *= iangdiff;                      // weight 3: angular differences between the two image axis
			iweight *= iweight;                       // use squared value

			ixs += xs * iweight;
			iys += ys * iweight;
			itotweight += iweight;
			
			v_xs.push_back( xs );
			v_ys.push_back( ys );
		}
	}
	// average difference between image pairs
	if( fmean_iangdiffN > 0. )
	{
		fmean_iangdiff /= fmean_iangdiffN;
	}
	else
	{
		fmean_iangdiff = 0.;
	}
	if( s.size() > 2 )
	{
		fiangdiff = fmean_iangdiff;
	}
	// check validity of weight
	if( itotweight > 0. )
	{
		ixs /= itotweight;
		iys /= itotweight;
		fShower_Xoffset = ixs;
		fShower_Yoffset = iys;
	}
	else
	{
		//std::cout << "Image weights invalid"<<std::endl;
        return false;
	}
	
    // (y sign flip!)
    fShower_Yoffset = -1.*fShower_Yoffset;

    double el = 0.;
	double az = 0.;
	slaDtp2s( -1.* fShower_Xoffset * TMath::DegToRad(),
							 fShower_Yoffset * TMath::DegToRad(),
							 fTelAzimuth * TMath::DegToRad(),
							 fTelElevation * TMath::DegToRad(),
							 &az, &el );
    
    fShower_Az = slaDranrm( az ) * TMath::RadToDeg();
    fShower_Ze = 90 - el* TMath::RadToDeg();

	return true;
}

/*
    "borrowed" from eventDisplay
    VGrIsuAnalyzer.cpp
      
    helper function for core reconstruction
*/

float rcs_perpendicular_dist( float xs, float ys, float xp, float yp, float m )
/* function to determine perpendicular distance from a point
   (xs,ys) to a line with slope m and passing through the point
   (xp,yp). Calculations in two dimensions.
*/
{
	float theta = 0.;
	float x = 0.;
	float y = 0.;
	float d = 0.;
	float dl = 0.;
	float dm = 0.;
	
	theta = atan( m );
	/* get direction cosines of the line from the slope of the line*/
	dl = cos( theta );
	dm = sin( theta );
	
	/* get x and y components of std::vector from (xp,yp) to (xs,ys) */
	x = xs - xp;
	y = ys - yp;
	
	/* get perpendicular distance */
	d = fabs( dl * y - dm * x );
	
	return d;
}

/*
    "borrowed" from eventDisplay
    VGrIsuAnalyzer.cpp
      
    helper function for core reconstruction
*/

int rcs_perpendicular_fit( std::vector<float> x, std::vector<float> y, std::vector<float> w, std::vector<float> m,
		unsigned int num_images, float* sx, float* sy, float* std )
/*
RETURN= 0 if no faults
ARGUMENT=x[10]     = x coor of point on line
         y[10]     = y coor of point on line
     w[10]     = weight of line
     m[10]     = slope of line
     num_images= number of lines
     sx        = x coor of point with minim. dist.
     sx        = y coor of point with minim. dist
     std       = rms distance from point to lines
    This procedure finds the point (sx,sy) that minimizes the square of the
perpendicular distances from the point to a set of lines.  The ith line
passes through the point (x[i],y[i]) and has slope m[i].
*/
{

	float totweight = 0.;
	float a1 = 0.;
	float a2 = 0.;
	float b1 = 0.;
	float b2 = 0.;
	float c1 = 0.;
	float c2 = 0.;
	float gamma = 0.;
	float D = 0.;
	float m2 = 0.;
	float d = 0.0;
	
	/* initialize variables */
	*sx = -999.;
	*sy = -999.;
	*std = 0.0;
	
	// check length of std::vectors
	
	if( x.size() == num_images && y.size() == num_images && w.size() == num_images && m.size() == num_images )
	{
		for( unsigned int i = 0; i < num_images; i++ )
		{
			totweight = totweight + w[i];
			
			m2 = m[i] * m[i];
			gamma  = 1.0 / ( 1. + m2 );
			
			/* set up constants for array  */
			D = y[i] - ( m[i] * x[i] );
			
			a1 = a1 + ( w[i] *  m2 * gamma );
			a2 = a2 + ( w[i] * ( -m[i] ) * gamma );
			b1 = a2;
			b2 = b2 + ( w[i] *  gamma );
			c1 = c1 + ( w[i] * D * m[i] * gamma );
			c2 = c2 + ( w[i] * ( -D ) * gamma );
			
		}
		/* do fit if have more than one telescope */
		if( ( num_images > 1 ) )
		{
			/* completed loop over images, now normalize weights */
			a1 = a1 / totweight;
			b1 = b1 / totweight;
			c1 = c1 / totweight;
			a2 = a2 / totweight;
			b2 = b2 / totweight;
			c2 = c2 / totweight;
			
			/*
			The source coordinates xs,ys should be solution
			of the equations system:
			a1*xs+b1*ys+c1=0.
			a2*xs+b2*ys+c2=0.
			*/
			
			*sx = -( c1 / b1 - c2 / b2 ) / ( a1 / b1 - a2 / b2 );
			*sy = -( c1 / a1 - c2 / a2 ) / ( b1 / a1 - b2 / a2 );
			
			/* std is average of square of distances to the line */
			for( unsigned int i = 0; i < num_images; i++ )
			{
				d = ( float )rcs_perpendicular_dist( ( float ) * sx, ( float ) * sy,
													 ( float )x[i], ( float )y[i], ( float )m[i] );
				*std = *std + d * d * w[i];
			}
			*std = *std / totweight;
		}
	}
	else
	{
		std::cout <<  "VGrIsuAnalyzer::rcs_perpendicular_fit error in std::vector length" << std::endl;
	}
	return 0;
}

/*
    "borrowed" from eventDisplay
    VGrIsuAnalyzer.cpp
      
    helper function for core reconstruction
*/

void setup_matrix( float matrix[3][3], float dl, float dm, float dn, bool bInvers )
{
	float sv = 0.;
	
	/* sv is the projection of the primary std::vector onto the xy plane */
	
	sv = sqrt( dl * dl + dm * dm );
	
	if( sv > 1.0E-09 )
	{
	
		/* rotation about z axis to place y axis in the plane
		   created by the vertical axis and the direction of the
		   incoming primary followed by a rotation about the new x
		   axis (still in the horizontal plane) until the new z axis
		   points in the direction of the primary.
		*/
		
		matrix[0][0] = -dm / sv;
		matrix[0][1] = dl / sv;
		matrix[0][2] = 0;
		
		matrix[1][0] = dn * dl / sv ;
		matrix[1][1] = dn * dm / sv;
		matrix[1][2] =  - sv;
		
		matrix[2][0] = -dl;
		matrix[2][1] = -dm;
		matrix[2][2] = -dn;
		
	}
	/* for verital incident showers, return identity matrix */
	else
	{
		matrix[0][0] = 1;
		matrix[0][1] = 0;
		matrix[0][2] = 0;
		
		matrix[1][0] = 0;
		matrix[1][1] = 1;
		matrix[1][2] = 0;
		
		matrix[2][0] = 0;
		matrix[2][1] = 0;
		matrix[2][2] = 1;
	}
	
	// invert matrix for rotations from shower coordinates into ground coordinates
	if( bInvers )
	{
		float temp = 0.;
		temp = matrix[0][1];
		matrix[0][1] = matrix[1][0];
		matrix[1][0] = temp;
		temp = matrix[0][2];
		matrix[0][2] = matrix[2][0];
		matrix[2][0] = temp;
		temp = matrix[1][2];
		matrix[1][2] = matrix[2][1];
		matrix[2][1] = temp;
	}
	
}

/*
    "borrowed" from eventDisplay
    VGrIsuAnalyzer.cpp
      
    helper function for core reconstruction
*/

void mtxmlt( float a[3][3], float b[3], float c[3] )
{
	for( int i = 0; i < 3; i++ )
	{
		c[i] = 0.0;
		for( int j = 0; j < 3; j++ )
		{
			c[i] += a[i][j] * b[j];
		}
	}
}

/*!

"borrowed" from eventDisplay
VSimpleStereoReconstructor.cpp
    
helper function for shower core reconstrction

RETURN=    None
ARGUMENT=  prim   =Simulated primary characteristics in the original
                   ground system.
          \par xfield  the X ground locations of a telescope
      \par yfield  the y ground locations of a telescope
      \par zfield  the z ground locations of a telescope
      \par xtelrot the telescope X location in the rotated reference frame.
      \par ytelrot the telescope Y location in the rotated reference frame.
      \par ztelrot the telescope Z location in the rotated reference frame.
      \par bInv do inverse rotation from shower coordinates into ground coordinates
Function to calculate the coor. of the primary and telescope in
the rotated frame.WHAT IS THE ROTATED FRAME? DOES THE ANALYSIS WORK EVEN
IF THERE IS NO SIMULATION SPECIFIC RECORD?
*/
void tel_impact( float xcos, float ycos, float xfield, float yfield, float zfield, float* xtelrot, float* ytelrot, float* ztelrot, bool bInv )
{
	float b[3] = { 0., 0., 0. };
	float c[3] = { 0., 0., 0. };
	float matrix[3][3] = { { 0., 0., 0. },
		{ 0., 0., 0. },
		{ 0., 0., 0. }
	};
	
	float dl = 0.;
	float dm = 0.;
	float dn = 0.;                               /*Direction cos of the primary in the ground frame*/
	
	/* determine the rotation matrix from setup_matrix */
	dl = xcos;
	dm = ycos;
	if( 1. - dl * dl - dm * dm < 0. )
	{
		dn = 0.;
	}
	else
	{
		dn = -sqrt( 1. - dl * dl - dm * dm );
	}
	setup_matrix( matrix, dl, dm, dn, bInv );
	for( unsigned int i = 0; i < 3; i++ )
	{
		c[i] = 0.;
	}
	
	/* determine the location of the telescope in the rotated frame */
	
	b[0] = xfield;
	b[1] = yfield;
	b[2] = zfield;
	if( c[0] )
	{
		dl = 0.;
	}
	if( c[1] )
	{
		dl = 0.;
	}
	if( c[2] )
	{
		dl = 0.;
	}
	
	mtxmlt( matrix, b, c );
	
	if( c[0] )
	{
		dl = 0.;
	}
	if( c[1] )
	{
		dl = 0.;
	}
	if( c[2] )
	{
		dl = 0.;
	}
	
	// (GM) small number check
	for( unsigned int i = 0; i < 3; i++ ) if( TMath::Abs( c[i] ) < 1.e-5 )
		{
			c[i] = 0.;
		}
		
	*xtelrot = c[0];
	*ytelrot = c[1];
	*ztelrot = c[2];
}

/*
* "borrowed" from eventDisplay
* VSimpleStereoReconstructor.cpp
*
* calculate shower core in ground coordinates and
* check validity of core reconstruction results
*/
bool fillShowerCore( float fTelElevation,
    float fTelAzimuth,
    float ximp,
    float yimp )
{
    // check validity
    if(!isnormal( ximp ) || !isnormal( yimp ) )
    {
        fShower_Xcore = -99999.;
        fShower_Ycore = -99999.;
        return false;
    }
    // reconstructed shower core in ground coordinates
    float i_xcos = 0.;
    float i_ycos = 0.;
    float zimp = 0.;
    float igz = 0.;
    // calculate z in shower coordinates (for z=0 in ground coordinates)
    if( fShower_Ze != 0. )
    {
        zimp = yimp / tan(( 90. - fShower_Ze ) * TMath::DegToRad() );
    }
    // calculate direction cosinii
    // taking telescope plane as reference plane.
    i_xcos = sin(( 90. - fTelElevation ) * TMath::DegToRad() )
             * sin(( fTelAzimuth - 180. ) * TMath::DegToRad() );
    if( fabs( i_xcos ) < 1.e-7 )
    {
        i_xcos = 0.;
    }
    i_ycos = sin(( 90. - fTelElevation ) * TMath::DegToRad() )
             * cos(( fTelAzimuth - 180. ) * TMath::DegToRad() );
    if( fabs( i_ycos ) < 1.e-7 )
    {
        i_ycos = 0.;
    }
    tel_impact( i_xcos, i_ycos, ximp, yimp, zimp, &fShower_Xcore, &fShower_Ycore, &igz, true );
    if( isinf( fShower_Xcore ) || isinf( fShower_Ycore )
            || TMath::IsNaN( fShower_Xcore ) || TMath::IsNaN( fShower_Ycore ) )
    {
        fShower_Xcore = -99999;
        fShower_Ycore = -99999;
        return false;
    }
    return true;
}

/*
    "borrowed" from eventDisplay
    VSimpleStereoReconstructor.cpp

    reconstruction of shower core
    Hofmann et al 1999, Method 1 (HEGRA method)
    shower core by intersection of lines connecting reconstruced shower
    direction and image centroids
    expected to be run after direction reconstruction
    corresponds to rcs_method4 in VArrayAnalyzer
*/
bool reconstruct_core( unsigned int i_ntel,
		double iShowerDir_xs,
		double iShowerDir_ys,
        double fTelElevation,
        double fTelAzimuth,
        double* iTelX,
		double* iTelY,
		double* iTelZ,
		double* img_size,
		double* img_cen_x,
		double* img_cen_y,
		double* img_width,
		double* img_length)
{
    // sign flip in reconstruction
	iShowerDir_ys *= -1.;
	
	// make sure that all data arrays exist
	if( !img_size || !img_cen_x || !img_cen_y
			|| !img_width || !img_length)
	{
        //std::cout << "Missing data: cannot reconstruct event."<<std::endl;
		return false;
	}
	
	////////////////////////////////////////////////
	// core reconstruction
	////////////////////////////////////////////////
	
	// calculated telescope positions in shower coordinates
	float i_xcos = sin( ( 90. - fTelElevation ) / TMath::RadToDeg() ) * sin( ( fTelAzimuth - 180. ) / TMath::RadToDeg() );
	float i_ycos = sin( ( 90. - fTelElevation ) / TMath::RadToDeg() ) * cos( ( fTelAzimuth - 180. ) / TMath::RadToDeg() );
	float i_xrot, i_yrot, i_zrot = 0.;
	
	float ximp = 0.;
	float yimp = 0.;
	float stdp = 0.;
	
	float i_cenx = 0.;
	float i_ceny = 0.;
	
	std::vector< float > m;
	std::vector< float > x;
	std::vector< float > y;
	std::vector< float > w;
	float iweight = 1.;
	
	for( unsigned int i = 0; i < i_ntel; i++ )
	{
        // length == length and width == width protect against negative estimators of the variance - NK
		if( img_size[i] > 0. && img_length[i] > 0. && img_length[i] == img_length[i] && img_width[i] == img_width[i])
		{
			// telescope coordinates
			// shower coordinates (telecope pointing)
			tel_impact( i_xcos, i_ycos, iTelX[i], iTelY[i], iTelZ[i], &i_xrot, &i_yrot, &i_zrot, false );
			x.push_back( i_xrot - iShowerDir_xs / TMath::RadToDeg() * i_zrot );
			y.push_back( i_yrot - iShowerDir_ys / TMath::RadToDeg() * i_zrot );
			
			// gradient of image
			i_cenx = img_cen_x[i] - iShowerDir_xs;
			i_ceny = img_cen_y[i] - iShowerDir_ys;
			if( i_cenx != 0. )
			{
				m.push_back( -1. * i_ceny / i_cenx );
			}
			else
			{
				m.push_back( 1.e9 );
			}
			// image weight
			iweight = img_size[i];
			iweight *= ( 1. - img_width[i] / img_length[i] );
			w.push_back( iweight * iweight );
		}
	}

    // check minimum angle between image lines; ignore if too small
    // Note difference to evndisp reconstruction: apply this here for 2-tel events only
    //
    double fAxesAngles_min = 0.; // NK - probably only matters if we ever implement disp. Setting to 0 for now.
    if( m.size() == 2 )
    {
        float iangdiff = fabs( atan( m[0] ) - atan( m[1] ) ) * TMath::RadToDeg();
        if( iangdiff < fAxesAngles_min || TMath::Abs( 180. - iangdiff ) < fAxesAngles_min )
        {
            fShower_Xcore = -99999.;
            fShower_Ycore = -99999.;
            fShower_Chi2 = 1.;
            return false;
        }
    }

	// Now call perpendicular_distance for the fit, returning ximp and yimp
	rcs_perpendicular_fit( x, y, w, m, ( int )w.size(), &ximp, &yimp, &stdp );
    
	// return to ground coordinates
    if( fillShowerCore( fTelElevation, fTelAzimuth, ximp, yimp ) )
    {
        fShower_Chi2 = 0.;
    }
    else
    {
        fShower_Chi2 = -1.;
    }
    fShower_stdP = stdp;
    return true;
}


/*
* Create an image in a single telescope for a given event number
* coordinate transformations done using GrOptics method GUtilityFuncts::sourceOnTelescopePlane
*/
TH2D* telEvent(int telNumber, int eventNumber){

    if(!f){
        std::cout<< "error reading file, try readFile(\"rootfile.root\")" <<std::endl;
        return nullptr;
    }
    if(!t){
        std::cout<<"error reading tree"<<std::endl;
        return nullptr;
    }

    // REL TO GrOptics COORDINATES
    
    // draw tree
    auto condition = Form("(telID==%d && eventNumber==%d )", telNumber, eventNumber);
    t->Draw("CX:CY:az:ze",condition,"goff");

    // read data from tree
    const int NCp = t->GetSelectedRows();
    auto cx = t->GetV1();
    auto cy = t->GetV2();
    
    auto prmAz = TMath::DegToRad()*t->GetV3()[0];
    prmAz = redang(M_PI - redang(prmAz - M_PI)); // CORSIKA to GrOptics
    auto prmZe = TMath::DegToRad()*t->GetV4()[0];
    // double telAz = prmAz;
    //double telAz = prmAz + fMag_Dec*TMath::DegToRad(); // unrotate array to correct for magnetic declination, ARRANG
    //double telZe = prmZe;

    double telAz = TMath::DegToRad()*fTel_Azimuth;
    double telZe = TMath::DegToRad()*fTel_Zenith;

    // sourceOnTelescopePlane
    double epsilon = numeric_limits<double>::epsilon();
    double xcos_t = sin(telZe)*sin(telAz);
    double ycos_t = sin(telZe)*cos(telAz);
    if (TMath::AreEqualAbs(xcos_t,0.0,epsilon)){xcos_t = 0.0;}
    if (TMath::AreEqualAbs(ycos_t,0.0,epsilon)){ycos_t = 0.0;}
    double zcos_t = sqrt(1-xcos_t*xcos_t-ycos_t*ycos_t);
    ROOT::Math::XYZVector nUnit_t(xcos_t,ycos_t,zcos_t);

    // and now rotation matrix to get to telescope coordinates
    ROOT::Math::Rotation3D rotM;
    ROOT::Math::RotationZ rz(telAz);
    ROOT::Math::RotationX rx(telZe);
    rotM = rx*rz;
    // Unrotate CORSIKA/ARRANG coordinates for magnetic declination
     double magDecRad = -fMag_Dec*TMath::DegToRad();
    // fill image
    TH2D* image = new TH2D(Form("T%d",telNumber), Form("T%d",telNumber), 32, -4.95, 4.95, 32, -4.95, 4.95);
    for(int i=0; i<NCp; i++){
        double xcos_s = -1*cy[i]*cos(magDecRad) + cx[i]*sin(magDecRad);
        double ycos_s = cx[i]*cos(magDecRad) + cy[i]*sin(magDecRad);
        if (TMath::AreEqualAbs(xcos_s,0.0,epsilon)){xcos_s = 0.0;}
        if (TMath::AreEqualAbs(ycos_s,0.0,epsilon)){ycos_s = 0.0;}
        double zcos_s = sqrt(1-xcos_s*xcos_s-ycos_s*ycos_s);
        ROOT::Math::XYZVector nUnit_s(xcos_s,ycos_s,zcos_s);
        // some vector algebra to find the vector to the intersection point
        double dotP = nUnit_s.Dot(nUnit_t);
        ROOT::Math::XYZVector tTos_vecGC = (nUnit_s/dotP) - nUnit_t;
        ROOT::Math::XYZVector tTos_vecTC = rotM*tTos_vecGC;
        if (TMath::AreEqualAbs(tTos_vecTC.X(),0.0,numeric_limits<double>::epsilon())) {tTos_vecTC.SetX(0.0);}
        if (TMath::AreEqualAbs(tTos_vecTC.Y(),0.0,numeric_limits<double>::epsilon())) {tTos_vecTC.SetY(0.0);}
        if (TMath::AreEqualAbs(tTos_vecTC.Z(),0.0,numeric_limits<double>::epsilon())) {tTos_vecTC.SetZ(0.0);}
        double imgX = TMath::RadToDeg()*tTos_vecTC.X();
        double imgY = TMath::RadToDeg()*tTos_vecTC.Y();

        // scatter by PSF
        std::tuple<double,double> coords = spread(imgX,imgY);
        double x = std::get<0>(coords);
        double y = std::get<1>(coords);
        if (!std::isfinite(x) || !std::isfinite(y)) continue;
        // sign flip telescope coordinates to camera coordinates: y-> -1*y
            // via GrOptics README:
                // "For historical reasons, the camera coordinate system's y axis
                //  is a reflection of the y-axis of the telescope coordinate"
    
        // okay but in GrOptics this turns into x-> -1*x, so is the reflection ON the y-axis, and not that the y coordinate is reflected? i.e. x-> -1*x???
        // https://github.com/groptics/GrOptics/blob/8fccd40fb8141f420c7e395626a623fd3baf7555/src/GArrayTel.cpp#L192

           image->Fill(-1*x, y, 1.0);
    }

      // Convert every pixel from photoelectrons to ADU
    // using its fixed pixel-specific conversion factor.
    if(gCapturePixelTruth){
        gTruthValid = false;
        gTruthPE.fill(0.0);
        gTruthADU.fill(0.0);

        for(int ix=1; ix<=kCameraBins; ix++){
            for(int iy=1; iy<=kCameraBins; iy++){
                int index = (iy-1)*kCameraBins + (ix-1);
                gTruthPE[index] = image->GetBinContent(ix,iy);
            }
        }
    }

    convertPhotoelectronsToADU(image, telNumber);

    if(gCapturePixelTruth){
        for(int ix=1; ix<=kCameraBins; ix++){
            for(int iy=1; iy<=kCameraBins; iy++){
                int index = (iy-1)*kCameraBins + (ix-1);
                gTruthADU[index] = image->GetBinContent(ix,iy);
            }
        }
        gTruthValid = true;
    }


    image = addNSB(image);
    image = addElectronics(image);

    // trigger threshold
    /*
    if(image->GetMaximum()<6.5*petoadu){
        image->Reset();
    }else{
        image = clean(image);
        image->Draw("COLZ");
    }
    */
       // Two-pixel trigger using the fixed conversion
// factor assigned to each individual pixel
bool trig = passesTwoPixelTrigger(
    image,
    telNumber
);

    
if(trig == false){
    image->Reset();
}
else{
    if(gApplyCleaning){
        image = clean(image, telNumber);
    }
}


    image->ResetStats();
    image->SetStats(0);

    image->GetXaxis()->SetLabelSize(0);
    image->GetYaxis()->SetLabelSize(0);
    image->GetXaxis()->SetTickLength(0);
    image->GetYaxis()->SetTickLength(0);
    
    return image;
    
}

/*
* get total signal in a pixel over all events in a single telescope
* check if cleaning is enabled and if pedestals are subtracted before running
*/
void paramPixel(){
    // check a file is loaded before trying to read data
    if(!f){
        std::cout << "No file loaded" << std::endl;
        return;
    }

    // openfile
    std::ofstream datafile;
    datafile.open("simpixel.csv", std::ios_base::app);

    // make all images in one telescope
    int N = t->GetEntries();

    const int tel = 1;
    for(int eventNumber=1; eventNumber<=N+1; eventNumber++){
        TH2D* image = telEvent(tel, eventNumber);
        int signal = image->GetBinContent(16,16); //central pixel
        // make sure image isnt empty
        if(image->GetSumOfWeights()!=0){
            datafile << signal << std::endl;
        }
        image->Delete();
        
    }
    datafile.close();
    // std::cout << "Parameterization completed " << std::endl;
}


/*
* Writes parameter distributions for each shower in a data file to CSV for making histograms like in Fegan 1997
*/
void paramCSV(bool reconstruct=false, int maxEvents=-1, const std::string& outputOverride=""){

    // check a file is loaded before trying to read data
    if(!f){
        std::cout << "No file loaded" << std::endl;
        return;
    }

    // openfile
    std::ofstream datafile;
    std::string output = f->GetName();
    output = output.substr(0,output.size()-5)+".threshold_clean.csv";
    if(!outputOverride.empty()) output = outputOverride;
    datafile.open(output);

    if(!reconstruct){
        datafile << "Event,Telescope,Npixel,MeanX,StdX,MeanY,StdY,Phi,Size,Length,Width,Miss,Distance,Azwidth,Alpha,TrueAz,TrueZe,TrueXcore,TrueYcore,TrueEnergy" << std::endl;
    }else{
        datafile << "Event,Telescope,Npixel,MeanX,StdX,MeanY,StdY,Phi,Size,Length,Width,Miss,Distance,Azwidth,Alpha,Az,Ze,Xcore,Ycore,stdP,TrueAz,TrueZe,TrueXcore,TrueYcore,TrueEnergy" << std::endl;
    }

    // make images and paramaterize every event in each telescope
    int N = t->GetEntries();
    // find event numbers
    t->Draw("eventNumber","","goff");
    int start = (int) t->GetV1()[0];
    int stop = (int) t->GetV1()[N-1];
    if(maxEvents > 0 && stop-start+1 > maxEvents){
        stop = start + maxEvents - 1;
    }
    for(int eventNumber=start; eventNumber<=stop; eventNumber++){
        std::cout << "Parameterizing event "<< eventNumber << std::endl;
        
        double* meanx = new double[Ntel];
        double* stdx = new double[Ntel];
        double* meany = new double[Ntel];
        double* stdy = new double[Ntel];
        double* phi = new double[Ntel];
        double* phi_rad = new double[Ntel];
        double* size = new double[Ntel];
        double* length = new double[Ntel];
        double* width = new double[Ntel];
        double* miss = new double[Ntel];
        double* dist = new double[Ntel];
        double* azwidth = new double[Ntel];
        double* alpha = new double[Ntel];
        int* npixel = new int[Ntel];
        double* TelX = new double[Ntel];
        double* TelY = new double[Ntel];
        double* TelZ = new double[Ntel];

        for(int i=0; i<Ntel; i++){
            TH2D* image = telEvent(i+1, eventNumber);
            // Count pixels remaining after trigger and image cleaning
    int nPix = 0;

    for(int ix=1; ix<=image->GetNbinsX(); ix++){
        for(int iy=1; iy<=image->GetNbinsY(); iy++){
            if(image->GetBinContent(ix,iy) != 0){
                nPix++;
            }
        }
    }

    npixel[i] = nPix;

            auto params = parameterize(image);
            image->Delete();

            meanx[i] = std::get<0>(params);
            stdx[i] = std::get<1>(params);
            meany[i] = std::get<2>(params);
            stdy[i] = std::get<3>(params);
            phi[i] = std::get<4>(params);
            phi_rad[i] = std::get<4>(params)*TMath::DegToRad();
            size[i] = std::get<5>(params);
            length[i] = std::get<6>(params);
            width[i] = std::get<7>(params);
            miss[i] = std::get<8>(params);
            dist[i] = std::get<9>(params);
            azwidth[i] = std::get<10>(params);
            alpha[i] = std::get<11>(params);

            // get telescope positions
            if(!f){
                std::cout<< "error reading file, try readFile(\"rootfile.root\")" <<std::endl;
            }
            if(!t){
                std::cout<<"error reading tree"<<std::endl;
            }

            // read event data
            auto condition = Form("eventNumber==%d", eventNumber);
            t->Draw("telXpos:telYpos:telZpos",condition,"goff");

            // convert from CORSIKA to GrOptics
            TelX[i]=-1*t->GetV2()[i];
            TelY[i]=t->GetV1()[i];
            TelZ[i]=t->GetV3()[i];
      
        }

        auto condition = Form("eventNumber==%d", eventNumber);
        t->Draw("energy:az:ze",condition,"goff");
        double energy = t->GetV1()[0];
        // double az = t->GetV2()[0];
        // // CORSIKA to GrOptics
        // az=TMath::RadToDeg()*redang(M_PI - redang(TMath::DegToRad()*az - M_PI));
        // az=az + fMag_Dec; // unrotate array to correct for magnetic declination, ARRANG
        // double ze = t->GetV3()[0];
        double az = fTel_Azimuth;
        double ze = fTel_Zenith;
        
        t->Draw("xCore:yCore",condition,"goff");
        // CORSIKA to GrOptics
        double xCore = -1*t->GetV2()[0];
        double yCore = t->GetV1()[0];

        if(!reconstruct){
            // write data to file
            for(int i = 0; i<Ntel; i++){
                datafile << eventNumber << "," << i+1 << "," << npixel[i] << "," << meanx[i] << "," << stdx[i] << "," << meany[i] << "," << stdy[i] << "," << phi[i] <<","<< size[i] << "," << length[i] << "," << width[i] << "," << miss[i] 
                    << "," << dist[i] << "," << azwidth[i] << "," << alpha[i] << "," << az << "," << ze << "," << xCore 
                    << "," << yCore << "," << energy << std::endl;   
            }
        }else{
            // reconstruction
            if(reconstruct_direction(Ntel,90-ze,az,size,meanx,meany,phi_rad,length,width)){

                if(reconstruct_core(Ntel, fShower_Xoffset, fShower_Yoffset, 90-ze, az, TelX, TelY, TelZ, size, meanx, meany, width, length)){

                    // write data to file
                    for(int i = 0; i<Ntel; i++){
                        datafile << eventNumber << "," << i+1 << "," << npixel[i] << "," << meanx[i] << "," << stdx[i] << "," << meany[i] << "," << stdy[i] << "," << phi[i] <<","<< size[i] << "," << length[i] << "," << width[i] << "," << miss[i] 
                            << "," << dist[i] << "," << azwidth[i] << "," << alpha[i] << "," << fShower_Az << "," 
                            << fShower_Ze << "," << fShower_Xcore << "," << fShower_Ycore << "," << fShower_stdP << "," 
                            << az << "," << ze << "," << xCore << "," << yCore << "," << energy << std::endl;   
                    }
                }
            }else{
                // write data to file
                for(int i = 0; i<Ntel; i++){
                        datafile << eventNumber << "," << i+1 << "," << npixel[i] << "," << meanx[i] << "," << stdx[i] << "," << meany[i] << "," << stdy[i] << "," << phi[i] <<","<< size[i] << "," << length[i] << "," << width[i] << "," << miss[i] 
                            << "," << dist[i] << "," << azwidth[i] << "," << alpha[i] << "," << "nan" << "," 
                            << "nan" << "," << "nan" << "," << "nan" << "," << "nan" << "," 
                            << az << "," << ze << "," << xCore << "," << yCore << "," << energy << std::endl;   
                    }
            }
        }

    }

    datafile.close();
    std::cout << "Parameterization completed " << std::endl;
}

/*
* Show the process of drawing Cherenkov photons, simulating noise and cleaning the image, then paramaterizing
*/
void showClean(int telNumber, int eventNumber){

    if(!f){
        std::cout<< "error reading file, try readFile(\"rootfile.root\")" <<std::endl;
        return;
    }
    if(!t){
        std::cout<<"error reading tree"<<std::endl;
        return;
    }

    // plot image 
    TCanvas *c = new TCanvas("show cleaning","show cleaning",1600,360);
    gStyle->SetPalette(57); // reset to default palette (kBird)
	c->Divide(4,1,0.01,0.01);

    //
    // Cherenkov photons - USE SAME COORDINATE TRANSFORMATION AS telEvent()
    //

    c->cd(1);

    // draw tree
    auto condition = Form("(telID==%d && eventNumber==%d )", telNumber, eventNumber);
    t->Draw("CX:CY:az:ze",condition,"goff");

    // read data from tree
    const int NCp = t->GetSelectedRows();
    auto cx = t->GetV1();
    auto cy = t->GetV2();
    
    auto prmAz = TMath::DegToRad()*t->GetV3()[0];
    prmAz = redang(M_PI - redang(prmAz - M_PI)); // CORSIKA to GrOptics
    auto prmZe = TMath::DegToRad()*t->GetV4()[0];
    // double telAz = prmAz;
    //double telAz = prmAz + fMag_Dec*TMath::DegToRad(); // unrotate array to correct for magnetic declination, ARRANG
    //double telZe = prmZe;

    double telAz = TMath::DegToRad()*fTel_Azimuth;
    double telZe = TMath::DegToRad()*fTel_Zenith;

    // sourceOnTelescopePlane
    double epsilon = numeric_limits<double>::epsilon();
    double xcos_t = sin(telZe)*sin(telAz);
    double ycos_t = sin(telZe)*cos(telAz);
    if (TMath::AreEqualAbs(xcos_t,0.0,epsilon)){xcos_t = 0.0;}
    if (TMath::AreEqualAbs(ycos_t,0.0,epsilon)){ycos_t = 0.0;}
    double zcos_t = sqrt(1-xcos_t*xcos_t-ycos_t*ycos_t);
    ROOT::Math::XYZVector nUnit_t(xcos_t,ycos_t,zcos_t);

    // rotation matrix
    ROOT::Math::Rotation3D rotM;
    ROOT::Math::RotationZ rz(telAz);
    ROOT::Math::RotationX rx(telZe);
    rotM = rx*rz;

    TH2D* image = new TH2D("Only Cherenkov Photons", "Only Cherenkov Photons", 32, -4.95, 4.95, 32, -4.95, 4.95);
    
    // fill image
    for(int i=0; i<NCp; i++){
        double xcos_s = -1*cy[i]; // CORSIKA to GrOptics
        double ycos_s = cx[i]; // CORSIKA to GrOptics
        if (TMath::AreEqualAbs(xcos_s,0.0,epsilon)){xcos_s = 0.0;}
        if (TMath::AreEqualAbs(ycos_s,0.0,epsilon)){ycos_s = 0.0;}
        double zcos_s = sqrt(1-xcos_s*xcos_s-ycos_s*ycos_s);
        ROOT::Math::XYZVector nUnit_s(xcos_s,ycos_s,zcos_s);
        double dotP = nUnit_s.Dot(nUnit_t);
        ROOT::Math::XYZVector tTos_vecGC = (nUnit_s/dotP) - nUnit_t;
        ROOT::Math::XYZVector tTos_vecTC = rotM*tTos_vecGC;
        if (TMath::AreEqualAbs(tTos_vecTC.X(),0.0,numeric_limits<double>::epsilon())) {tTos_vecTC.SetX(0.0);}
        if (TMath::AreEqualAbs(tTos_vecTC.Y(),0.0,numeric_limits<double>::epsilon())) {tTos_vecTC.SetY(0.0);}
        if (TMath::AreEqualAbs(tTos_vecTC.Z(),0.0,numeric_limits<double>::epsilon())) {tTos_vecTC.SetZ(0.0);}
        double imgX = TMath::RadToDeg()*tTos_vecTC.X();
        double imgY = TMath::RadToDeg()*tTos_vecTC.Y();

        // scatter by PSF
        std::tuple<double,double> coords = spread(imgX,imgY);
        double x = std::get<0>(coords);
        double y = std::get<1>(coords);
        if (!std::isfinite(x) || !std::isfinite(y)) continue;
           image->Fill(-1*x, y, 1.0);
    }
           convertPhotoelectronsToADU(
    image,
    telNumber
);
    image->ResetStats();
    image->SetStats(0);
    image->GetXaxis()->SetLabelSize(0);
    image->GetYaxis()->SetLabelSize(0);
    image->GetXaxis()->SetTickLength(0);
    image->GetYaxis()->SetTickLength(0);
    image->DrawCopy("COLZ1","");

    //
    // Add noise
    //
    c->cd(2);
    image = addNSB(image);
    image = addElectronics(image);
    image->SetTitle("NSB Added");
    image->DrawCopy("COLZ1","");    

    //
    // Apply trigger
    //
    c->cd(3);

    // 2-pixel trigger in quadrants - SAME AS telEvent()
bool trig =
    passesTwoPixelTrigger(
        image,
        telNumber
    );
    if(!trig){
        image->Reset();
    } else {
        image = clean(image,telNumber);
    }

    image->SetTitle("After Cleaning");
    image->DrawCopy("COLZ1","");

    //
    // Parameterize
    //
    c->cd(4);
    image->SetTitle("Parameterized");
    image->DrawCopy("COLZ1","");

    auto params = parameterize(image);
    image->Delete();

    TEllipse *e = new TEllipse(std::get<0>(params), std::get<2>(params), std::get<6>(params), std::get<7>(params), 0, 360, std::get<4>(params));
    e->SetFillStyle(0);
    e->SetLineWidth(4);
    e->Draw("SAME");
}

/*
* Display timing gradient of images in all telescopes for a given event number, and plot
* arrival time as a function of Cherenkov photon position in camera
*/
void timegrad(int eventNumber){

    if(!f){
        std::cout<< "error reading file, try readFile(\"rootfile.root\")" <<std::endl;
    }
    if(!t){
        std::cout<<"error reading tree"<<std::endl;
    }

    // plot image from each telescope
    TCanvas *it = new TCanvas("Image Timing","Image Timing",800,720);
    it->Divide(ceil(sqrt(Ntel)),ceil(sqrt(Ntel)),0.01,0.01);

    gStyle->SetPalette(75); //kCherry

    // plot arrival times for each telescope
    TCanvas *h = new TCanvas("Arrival Times","Arrival Times",800,720);
    h->Divide(ceil(sqrt(Ntel)),ceil(sqrt(Ntel)),0.01,0.01);

    for(int i=0; i<Ntel; i++){
        gPad->SetTopMargin(0.1);
        gPad->SetBottomMargin(0.01);
        gPad->SetLeftMargin(0.01);

        // draw tree
        auto condition = Form("(telID==%d && eventNumber==%d )", i+1, eventNumber);
        t->Draw("CX:CY:CTime",condition,"goff");

        // read data from tree
        const int NCp = t->GetSelectedRows();
        auto imgX = t->GetV1();
        auto imgY = t->GetV2();
        auto imgT = t->GetV3();

        TH2D* time_grad = new TH2D(Form("T%d",i+1), Form("T%d",i+1), 32, -4.95, 4.95, 32, -4.95, 4.95 );
        TH2D* tmp = (TH2D*)time_grad->Clone();
        TH1D* arrival = new TH1D(Form("T%d",i+1), Form("T%d",i+1), 500, 0, 50 );

        // fill image
        for(int i=0; i<NCp; i++){
            // scatter by PSF
            std::tuple<double,double> coords = spread(imgX[i],imgY[i]);
            double x = std::get<0>(coords);
            double y = std::get<1>(coords);
            if (!std::isfinite(x) || !std::isfinite(y)) continue;
            // sign flip ground->sky
             tmp->Fill(x, -1*y, 1.0);
            if(imgT[i]<1e-9){ // prevent empty bins
                time_grad->Fill(x,-1*y,1e-9);
            }else{
                time_grad->Fill(x,-1*y,imgT[i]);
            }
            
            arrival->Fill(imgT[i]);
        }

        // average arrival time in each pixel
        int bin=0;
        for(int i=1; i<=32; i++){
            for(int j=1; j<=32; j++){
                bin = time_grad->GetBin(i,j);
                if(tmp->GetBinContent(bin)){ //dont divide by zero
                    time_grad->SetBinContent(bin,time_grad->GetBinContent(bin)/tmp->GetBinContent(bin));
                }
            }
        }
         
        convertPhotoelectronsToADU(
    tmp,
    i + 1
);
        // apply cleaning 
        tmp = addNSB(tmp);
        tmp = addElectronics(tmp);

        // trigger threshold
       if(!passesTwoPixelTrigger(tmp, i + 1)){
            tmp->Reset();
        }else{
            tmp = clean(tmp, i + 1);
            //tmp->Draw("COLZ");
        }

        //figure out which pixels to remove
        for(int i=1; i<=32; i++){
            for(int j=1; j<=32; j++){
                bin = time_grad->GetBin(i,j);
                if(tmp->GetBinContent(bin)==0){ //dont divide by zero
                    time_grad->SetBinContent(bin,0);
                }
            }
        }

        arrival->GetXaxis()->SetTitle("Cherenkov photon arrival time (ns)");
        arrival->GetYaxis()->SetTitle("Cherenkov photon count");
        arrival->ResetStats();
        arrival->SetStats(0);

        time_grad->ResetStats();
        time_grad->SetStats(0);
        time_grad->GetZaxis()->SetTitle("average Cherenkov photon arrival time (ns)");
        int min = arrival->GetBinLowEdge(arrival->FindFirstBinAbove(0));
        //int max = 1 + arrival->GetBinLowEdge(arrival->FindLastBinAbove(0));
        //int max = time_grad->GetBinContent(arrival->GetBinLowEdge(arrival->FindLastBinAbove(0));
        //time_grad->GetZaxis()->SetRangeUser(min,max);
        time_grad->SetMinimum(min);

        time_grad->GetXaxis()->SetLabelSize(0);
        time_grad->GetYaxis()->SetLabelSize(0);
        time_grad->GetXaxis()->SetTickLength(0);
        time_grad->GetYaxis()->SetTickLength(0);

        tmp->Delete();

        it->cd(i+1);
        gPad->SetRightMargin(0.2);
        time_grad->DrawCopy("COLZ1","");
        h->cd(i+1);
        gPad->SetRightMargin(0.1);
        arrival->DrawCopy();

        time_grad->Delete();
        arrival->Delete();
    }
}
/*
* Display images from all telescope for a given event number, and the position of the
* shower core relative to the telescopes
*/
void panodisplay(int eventNumber){

    // debug
    //TStopwatch t;
    //t.Start();

    // plot image from each telescope
    TCanvas *c = new TCanvas("Array Event","Array Event",800,720);
    gStyle->SetPalette(57); // reset to default palette (kBird)
	c->Divide(ceil(sqrt(Ntel)),ceil(sqrt(Ntel)),0.01,0.01);
    
    double* meanx = new double[Ntel];
    double* stdx = new double[Ntel];
    double* meany = new double[Ntel];
    double* stdy = new double[Ntel];
    double* phi = new double[Ntel];
    double* phi_rad = new double[Ntel];
    double* size = new double[Ntel];
    double* length = new double[Ntel];
    double* width = new double[Ntel];
    double* miss = new double[Ntel];
    double* dist = new double[Ntel];
    double* alpha = new double[Ntel];

    double* TelX = new double[Ntel];
    double* TelY = new double[Ntel];
    double* TelZ = new double[Ntel];

    for(int i=0; i<Ntel; i++){
        c->cd(i+1);
        gPad->SetTopMargin(0.1);
        gPad->SetBottomMargin(0.01);
        gPad->SetLeftMargin(0.01);
        gPad->SetRightMargin(0.15);

        TH2D* image = telEvent(i+1, eventNumber);
        image->DrawCopy("COLZ1","");
        // parameterization
        auto params = parameterize(image);
        image->Delete();

        TEllipse *e = new TEllipse(std::get<0>(params), std::get<2>(params), std::get<6>(params), std::get<7>(params), 0, 360, std::get<4>(params));
	    e->SetFillStyle(0);
	    e->SetLineWidth(4);
	    e->Draw("SAME");

        meanx[i]=std::get<0>(params);
        stdx[i]=std::get<1>(params);
        meany[i]=std::get<2>(params);
        stdy[i]=std::get<3>(params);
        phi[i]=std::get<4>(params);
        phi_rad[i]=std::get<4>(params)*TMath::DegToRad();
        size[i]=std::get<5>(params);
        length[i]=std::get<6>(params);
        width[i]=std::get<7>(params);
        miss[i] = std::get<8>(params);
        dist[i] = std::get<9>(params);
        alpha[i]=std::get<11>(params);

        TString parameterInfo = Form(
        "=======================\n"
        "TELESCOPE:\t%d\n"
        "-----------------------\n"
        "MEAN-X:\t\t%f\n"
        "SIGMA-X:\t%f\n"
        "MEAN-Y:\t\t%f\n"
        "SIGMA-Y:\t%f\n"
        "PHI:\t\t%f\n"
        "SIZE:\t\t%f\n"
        "LENGTH:\t\t%f\n"
        "WIDTH:\t\t%f\n"
        "MISS:\t\t%f\n"
        "DIST:\t\t%f\n"
        "ALPHA:\t\t%f\n",
        i+1, meanx[i],stdx[i],meany[i],stdy[i],phi[i],size[i],length[i],width[i],miss[i],dist[i],alpha[i]);

        std::cout<<parameterInfo<<std::endl;

        // Visualize Alpha
        /*
        // image axis
        if( size[i] != 0. ){
            double m1 = ( sin(phi_rad[i]) / cos(phi_rad[i]) );
            TF1 *f = new TF1("f","[0]*(x-[1])+[2]",-5,5); 
            f->SetParameters(m1,meanx[i],meany[i]);
            f->SetLineColor(kBlack);
            f->SetLineWidth(2);
            f->Draw("SAME");

            // center to centroid
            double m2 = meany[i]/meanx[i];
            TF1 *c = new TF1("c","[0]*x",-5,5); 
            c->SetParameters(m2);
            c->SetLineColor(kRed);
            c->SetLineWidth(2);
            c->Draw("SAME");

        }
        */
        
        // get telescope positions
        if(!f){
            std::cout<< "error reading file, try readFile(\"rootfile.root\")" <<std::endl;
        }
        if(!t){
            std::cout<<"error reading tree"<<std::endl;
        }

        // read event data
        auto condition = Form("eventNumber==%d", eventNumber);
        t->Draw("telXpos:telYpos:telZpos",condition,"goff");

        // convert CORSIKA to GrOptics
        TelX[i]=-1*t->GetV2()[i];
        TelY[i]=t->GetV1()[i];
        TelZ[i]=t->GetV3()[i];
    }

    auto condition = Form("eventNumber==%d", eventNumber);
    t->Draw("az:ze",condition,"goff");
    double az = t->GetV1()[0];
    // CORSIKA to GrOptics
    az=TMath::RadToDeg()*redang(M_PI - redang(TMath::DegToRad()*az - M_PI));
    az=az + fMag_Dec; // unrotate array to correct for magnetic declination, ARRANG
    double ze = t->GetV2()[0];
    // double az = fTel_Azimuth;
    // double ze = fTel_Zenith;

    // showerInfo
    std::cout<< "Simulated Shower Params:" << std::endl << showerInfo(eventNumber) << std::endl ;

    // plot image of telescope and shower core positions
    TCanvas *m = new TCanvas("Event Map","Event Map",840,720);
    TMultiGraph *map = eventMap(eventNumber);

    gPad->SetTopMargin(0.1);
    gPad->SetBottomMargin(0.1);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);

    // reconstruction
    if(reconstruct_direction(Ntel,90-ze,az,size,meanx,meany,phi_rad,length,width)){
        std::cout<<"Reconstructed Direction: "<<fShower_Az <<", " << fShower_Ze <<std::endl;

        // draw telescopes
        if(reconstruct_core(Ntel, fShower_Xoffset, fShower_Yoffset, 90-ze ,az,TelX, TelY, TelZ, size, meanx, meany, width, length)){
            std::cout<<"Reconstructed Core: "<< fShower_Xcore << " m" << ", " << fShower_Ycore << " m" << ", +/- " << fShower_stdP << " m" << std::endl;

            // point
            // plot core
            TGraph* g = new TGraph(1);
            g->SetMarkerStyle(34);
            //g->SetMarkerSize(3);
            g->SetMarkerColor(kBlue);
            g->SetPoint(0,fShower_Xcore,fShower_Ycore);

            /*
            // label point
            TLatex *l1 = new TLatex(coreX,coreY-50,"reconstructed core");
            l1->SetTextSize(0.025);
            l1->SetTextFont(42);
            l1->SetTextAlign(21);
            TLatex *l2 = new TLatex(coreX,coreY-75,Form("(%.2f,%.2f)",coreX,coreY));
            l2->SetTextSize(0.025);
            l2->SetTextFont(42);
            l2->SetTextAlign(21);
            
            g->GetListOfFunctions()->Add(l1);
            g->GetListOfFunctions()->Add(l2);
            */
            g->Draw("AP SAME");

            map->Add(g);   
            
        }
    }

    map->Draw("AP");

    // debug
    //t.Stop();
    //t.Print();
}


// Count nonzero surviving pixels after cleaning

int countNonzeroPixels(TH2D* image)
{
    int nPix = 0;

    int binsX = image->GetNbinsX();
    int binsY = image->GetNbinsY();

    for(int ix = 1; ix <= binsX; ix++){
        for(int iy = 1; iy <= binsY; iy++){
            if(image->GetBinContent(ix, iy) > 0){
                nPix++;
            }
        }
    }

    return nPix;
}


// Get unique event numbers from proton tree

std::vector<int> getManualUniqueEvents_thresholdscan()
{
    std::vector<int> events;

    if(!t){
        std::cout << "No tree loaded." << std::endl;
        return events;
    }

    std::set<int> uniqueEvents;

    t->SetEstimate(t->GetEntries() + 1);

    Long64_t nSelected = t->Draw("eventNumber", "", "goff");
    double* eventVals = t->GetV1();

    for(Long64_t i = 0; i < nSelected; i++){
        uniqueEvents.insert((int)eventVals[i]);
    }

    for(auto ev : uniqueEvents){
        events.push_back(ev);
    }

    return events;
}


// Count images with at least 3 pixels after cleaning

int countSurvivingImages(double imageThr, double borderThr)
{
    setCleaningThresholds(imageThr, borderThr);

    std::vector<int> events = getManualUniqueEvents_thresholdscan();

    int nSurvived = 0;

    for(auto ev : events){

        for(int tel = 1; tel <= Ntel; tel++){

            TH2D* image = telEvent(tel, ev);

            if(!image) continue;

            int nPix = countNonzeroPixels(image);

            if(nPix >= 3){
                nSurvived++;
            }

            image->Delete();
        }
    }

    return nSurvived;
}


// Threshold scan for one ROOT file and one image-threshold job
// Proton threshold scan with pixel-dependent Gaussian pedestal values
void thresholdScanOneRootOneImageThr(
    std::string rootfile,
    int fileID,
    int imageJobID,
    double thrMin = 0.0,
    double thrMax = 5.0,
    double step   = 0.1,
    std::string outdir = "threshold_scan_proton_pedvar7p9_original_0to5_step0p1_parts"
)
{
    readFile(rootfile);

    int nImageThresholds = int((thrMax - thrMin) / step) + 1;

    if(imageJobID < 0 || imageJobID >= nImageThresholds){
        std::cout << "Invalid imageJobID = " << imageJobID << std::endl;
        std::cout << "Allowed imageJobID range: 0 to "
                  << nImageThresholds - 1 << std::endl;
        return;
    }

    double imageThr = thrMin + imageJobID * step;

    std::string safeImageThr = Form("%.2f", imageThr);
    for(char &c : safeImageThr){
        if(c == '.') c = 'p';
    }

    std::string outfile = Form(
        "%s/part_file_%04d_imageThr_%s.csv",
        outdir.c_str(),
        fileID,
        safeImageThr.c_str()
    );

    std::ofstream out(outfile);
    out << "file_id,rootfile,image_threshold,border_threshold,n_images\n";

    std::cout << "========================================" << std::endl;
    std::cout << "Running proton threshold scan" << std::endl;
    std::cout << "Pixel-dependent Gaussian pedvar: mean = 7.9 ADU, sigma = 1.56 ADU" << std::endl;
    std::cout << "fileID = " << fileID << std::endl;
    std::cout << "rootfile = " << rootfile << std::endl;
    std::cout << "imageJobID = " << imageJobID << std::endl;
    std::cout << "image threshold = " << imageThr << std::endl;
    std::cout << "Output = " << outfile << std::endl;
    std::cout << "========================================" << std::endl;

    for(double borderThr = thrMin; borderThr <= thrMax + 1e-9; borderThr += step){

        if(borderThr > imageThr) continue;

        int nImages = countSurvivingImages(imageThr, borderThr);

        out << fileID << ","
            << rootfile << ","
            << imageThr << ","
            << borderThr << ","
            << nImages << "\n";

        std::cout << "fileID = " << fileID
                  << ", image threshold = " << imageThr
                  << ", border threshold = " << borderThr
                  << ", surviving images = " << nImages
                  << std::endl;
    }

    out.close();

    std::cout << "Finished fileID = " << fileID
              << ", imageJobID = " << imageJobID << std::endl;
}

void saveImageMatrixCSV(TH2D* image, std::string filename)
{
    std::ofstream out(filename);

    int binsX = image->GetNbinsX();
    int binsY = image->GetNbinsY();

    for(int j = 1; j <= binsY; j++){

        for(int i = 1; i <= binsX; i++){

            out << image->GetBinContent(i, j);

            if(i < binsX){
                out << ",";
            }
        }

        out << "\n";
    }

    out.close();
}

void exportPixelTruth95(int eventNumber, int telNumber)
{
    bool oldCapture = gCapturePixelTruth;
    bool oldCleaning = gApplyCleaning;

    double oldImageThr = gImageThreshold;
    double oldBorderThr = gBorderThreshold;


    gCapturePixelTruth = true;
    gApplyCleaning = false;

    r->SetSeed(seed);

    TH2D* raw =
        telEvent(telNumber, eventNumber);


    if(!raw || !gTruthValid){

        if(raw){
            raw->Delete();
        }

        std::cout
            << "Failed to capture pixel truth."
            << std::endl;

        gCapturePixelTruth = oldCapture;
        gApplyCleaning = oldCleaning;

        setCleaningThresholds(
            oldImageThr,
            oldBorderThr
        );

        return;
    }


    auto truthPE = gTruthPE;
    auto truthADU = gTruthADU;


    std::string rawfile = Form(
        "proton_event%d_tel%d_raw.csv",
        eventNumber,
        telNumber
    );

    saveImageMatrixCSV(
        raw,
        rawfile
    );


    gCapturePixelTruth = false;
    gApplyCleaning = true;


    r->SetSeed(seed);

    setCleaningThresholds(
        4.0,
        2.0
    );

    TH2D* image42 =
        telEvent(telNumber, eventNumber);


    if(!image42){

        raw->Delete();

        gCapturePixelTruth = oldCapture;
        gApplyCleaning = oldCleaning;

        setCleaningThresholds(
            oldImageThr,
            oldBorderThr
        );

        return;
    }


    std::string clean42file = Form(
        "proton_event%d_tel%d_4_2.csv",
        eventNumber,
        telNumber
    );

    saveImageMatrixCSV(
        image42,
        clean42file
    );


    r->SetSeed(seed);

    setCleaningThresholds(
        7.4,
        4.0
    );

    TH2D* image95 =
        telEvent(telNumber, eventNumber);


    if(!image95){

        raw->Delete();
        image42->Delete();

        gCapturePixelTruth = oldCapture;
        gApplyCleaning = oldCleaning;

        setCleaningThresholds(
            oldImageThr,
            oldBorderThr
        );

        return;
    }


    std::string clean95file = Form(
        "proton_event%d_tel%d_7p4_4p0.csv",
        eventNumber,
        telNumber
    );

    saveImageMatrixCSV(
        image95,
        clean95file
    );


    std::string filename = Form(
        "proton_event%d_tel%d_pixel_truth.csv",
        eventNumber,
        telNumber
    );


    std::ofstream out(filename);

    out << "x,y,truth_PE,truth_ADU,"
        << "cleaned_4_2,flag_4_2,"
        << "cleaned_7p4_4p0,flag_7p4_4p0\n";


    int nTruth = 0;

    int signalKept42 = 0;
    int signalKept95 = 0;

    int noiseKept42 = 0;
    int noiseKept95 = 0;


    for(int iy=1;
        iy<=kCameraBins;
        iy++){

        for(int ix=1;
            ix<=kCameraBins;
            ix++){

            int index =
                (iy-1) *
                kCameraBins +
                (ix-1);


            double pe =
                truthPE[index];

            double adu =
                truthADU[index];


            double charge42 =
                image42->GetBinContent(
                    ix,
                    iy
                );

            double charge95 =
                image95->GetBinContent(
                    ix,
                    iy
                );


            bool hasSignal = false;

            if(pe > 0){
                hasSignal = true;
            }


            bool kept42 = false;

            if(charge42 != 0){
                kept42 = true;
            }


            bool kept95 = false;

            if(charge95 != 0){
                kept95 = true;
            }


            int flag42 = 0;

            if(hasSignal){

                if(kept42){
                    flag42 = 1;
                }
                else{
                    flag42 = 2;
                }
            }
            else{

                if(kept42){
                    flag42 = 3;
                }
                else{
                    flag42 = 0;
                }
            }


            int flag95 = 0;

            if(hasSignal){

                if(kept95){
                    flag95 = 1;
                }
                else{
                    flag95 = 2;
                }
            }
            else{

                if(kept95){
                    flag95 = 3;
                }
                else{
                    flag95 = 0;
                }
            }


            if(hasSignal){
                nTruth++;
            }

            if(hasSignal && kept42){
                signalKept42++;
            }

            if(hasSignal && kept95){
                signalKept95++;
            }

            if(!hasSignal && kept42){
                noiseKept42++;
            }

            if(!hasSignal && kept95){
                noiseKept95++;
            }


            out << ix << ","
                << iy << ","
                << pe << ","
                << adu << ","
                << charge42 << ","
                << flag42 << ","
                << charge95 << ","
                << flag95
                << "\n";
        }
    }


    out.close();


    std::cout
        << "Cherenkov pixels: "
        << nTruth
        << std::endl;

    std::cout
        << "4/2: Signal kept = "
        << signalKept42
        << ", Noise-only kept = "
        << noiseKept42
        << std::endl;

    std::cout
        << "7.4/4.0: Signal kept = "
        << signalKept95
        << ", Noise-only kept = "
        << noiseKept95
        << std::endl;


    std::cout
        << "Saved raw image: "
        << rawfile
        << std::endl;

    std::cout
        << "Saved 4/2 image: "
        << clean42file
        << std::endl;

    std::cout
        << "Saved 7.4/4.0 image: "
        << clean95file
        << std::endl;

    std::cout
        << "Saved pixel truth: "
        << filename
        << std::endl;


    raw->Delete();
    image42->Delete();
    image95->Delete();


    gCapturePixelTruth = oldCapture;
    gApplyCleaning = oldCleaning;

    setCleaningThresholds(
        oldImageThr,
        oldBorderThr
    );
}

void exportPixelTruth95NSB(int eventNumber, int telNumber, bool addNSB = true)
{
    bool oldNSB = gAddNSB;

    gAddNSB = addNSB;

    exportPixelTruth95(eventNumber, telNumber);

    gAddNSB = oldNSB;
}

void runProtonPixelTruthSummary(const std::string& outfile, bool addNSB = true)
{
    bool oldCapture = gCapturePixelTruth;
    bool oldCleaning = gApplyCleaning;
    bool oldNSB = gAddNSB;

    double oldImageThr = gImageThreshold;
    double oldBorderThr = gBorderThreshold;

    gAddNSB = addNSB;

    std::ofstream out(outfile);

    if(!out.is_open()){
        std::cout << "Could not open output file." << std::endl;
        return;
    }

         out << "event,"
        << "trigger_pass,"
        << "truth_pixels,"
        << "truth_charge_ADU,"

        << "cleaned_pixels_4_2,"
        << "signal_pixels_4_2,"
        << "noise_pixels_4_2,"
        << "signal_charge_4_2,"
        << "charge_retention_4_2,"
        << "MeanX_4_2,"
        << "StdX_4_2,"
        << "MeanY_4_2,"
        << "StdY_4_2,"
        << "Phi_4_2,"
        << "Size_4_2,"
        << "Length_4_2,"
        << "Width_4_2,"
        << "Miss_4_2,"
        << "Distance_4_2,"
        << "Azwidth_4_2,"
        << "Alpha_4_2,"

        << "cleaned_pixels_7p4_4p0,"
        << "signal_pixels_7p4_4p0,"
        << "noise_pixels_7p4_4p0,"
        << "signal_charge_7p4_4p0,"
        << "charge_retention_7p4_4p0,"
        << "MeanX_7p4_4p0,"
        << "StdX_7p4_4p0,"
        << "MeanY_7p4_4p0,"
        << "StdY_7p4_4p0,"
        << "Phi_7p4_4p0,"
        << "Size_7p4_4p0,"
        << "Length_7p4_4p0,"
        << "Width_7p4_4p0,"
        << "Miss_7p4_4p0,"
        << "Distance_7p4_4p0,"
        << "Azwidth_7p4_4p0,"
        << "Alpha_7p4_4p0\n";

    // Find all proton event numbers for telescope 1

    Long64_t nRows =
        t->Draw("eventNumber", "telID==1", "goff");

    t->SetEstimate(nRows + 1);

    nRows =
        t->Draw("eventNumber", "telID==1", "goff");

    std::set<int> eventIDs;

    for(Long64_t i=0; i<nRows; i++){
        eventIDs.insert((int)t->GetV1()[i]);
    }

    std::cout << "Events found: "
              << eventIDs.size()
              << std::endl;


    int processed = 0;


    for(int eventNumber : eventIDs){

        // Raw image: capture true Cherenkov signal

        gCapturePixelTruth = true;
        gApplyCleaning = false;

        r->SetSeed(seed);

        TH2D* raw =
            telEvent(1, eventNumber);

        if(!raw || !gTruthValid){

            if(raw){
                raw->Delete();
            }

            std::cout
                << "Skipping event "
                << eventNumber
                << std::endl;

            continue;
        }


        auto truthPE = gTruthPE;
        auto truthADU = gTruthADU;


        int truthPixels = 0;
        double totalTruthCharge = 0.0;

        for(int i=0;
            i<kCameraBins*kCameraBins;
            i++){

            if(truthPE[i] > 0){
                truthPixels++;
            }

            totalTruthCharge +=
                truthADU[i];
        }


        int rawPixels = 0;

        for(int ix=1;
            ix<=kCameraBins;
            ix++){

            for(int iy=1;
                iy<=kCameraBins;
                iy++){

                if(raw->GetBinContent(ix,iy) != 0){
                    rawPixels++;
                }
            }
        }


        bool triggerPass = false;

        if(rawPixels > 0){
            triggerPass = true;
        }


        raw->Delete();


        // 4 / 2 cleaning

        gCapturePixelTruth = false;
        gApplyCleaning = true;

        setCleaningThresholds(4.0, 2.0);

        r->SetSeed(seed);

        TH2D* image42 =
            telEvent(1, eventNumber);


        int cleaned42 = 0;
        int signal42 = 0;
        int noise42 = 0;

        double signalCharge42 = 0.0;
        double meanx42=0.0, stdx42=0.0, meany42=0.0, stdy42=0.0;
        double phi42=0.0, size42=0.0, length42=0.0, width42=0.0;
        double miss42=0.0, distance42=0.0, azwidth42=0.0, alpha42=0.0;

        if(image42){

            for(int iy=1;
                iy<=kCameraBins;
                iy++){

                for(int ix=1;
                    ix<=kCameraBins;
                    ix++){

                    double charge =
                        image42->GetBinContent(
                            ix,
                            iy
                        );

                    if(charge != 0){

                        cleaned42++;

                        int index =
                            (iy-1) *
                            kCameraBins +
                            (ix-1);

                        if(truthPE[index] > 0){

                            signal42++;

                            signalCharge42 +=
                                truthADU[index];
                        }
                        else{

                            noise42++;
                        }
                    }
                }
            }
                        if(cleaned42 > 0){
                auto p42 = parameterize(image42);

                meanx42 = std::get<0>(p42);
                stdx42 = std::get<1>(p42);
                meany42 = std::get<2>(p42);
                stdy42 = std::get<3>(p42);
                phi42 = std::get<4>(p42);
                size42 = std::get<5>(p42);
                length42 = std::get<6>(p42);
                width42 = std::get<7>(p42);
                miss42 = std::get<8>(p42);
                distance42 = std::get<9>(p42);
                azwidth42 = std::get<10>(p42);
                alpha42 = std::get<11>(p42);
            }

            image42->Delete();
        }


        // 7.4 / 4.0 cleaning

        setCleaningThresholds(7.4, 4.0);

        r->SetSeed(seed);

        TH2D* image95 =
            telEvent(1, eventNumber);


        int cleaned95 = 0;
        int signal95 = 0;
        int noise95 = 0;

        double signalCharge95 = 0.0;
        double meanx95=0.0, stdx95=0.0, meany95=0.0, stdy95=0.0;
        double phi95=0.0, size95=0.0, length95=0.0, width95=0.0;
        double miss95=0.0, distance95=0.0, azwidth95=0.0, alpha95=0.0;

        if(image95){

            for(int iy=1;
                iy<=kCameraBins;
                iy++){

                for(int ix=1;
                    ix<=kCameraBins;
                    ix++){

                    double charge =
                        image95->GetBinContent(
                            ix,
                            iy
                        );

                    if(charge != 0){

                        cleaned95++;

                        int index =
                            (iy-1) *
                            kCameraBins +
                            (ix-1);

                        if(truthPE[index] > 0){

                            signal95++;

                            signalCharge95 +=
                                truthADU[index];
                        }
                        else{

                            noise95++;
                        }
                    }
                }
            }
            
              if(cleaned95 > 0){
                auto p95 = parameterize(image95);

                meanx95 = std::get<0>(p95);
                stdx95 = std::get<1>(p95);
                meany95 = std::get<2>(p95);
                stdy95 = std::get<3>(p95);
                phi95 = std::get<4>(p95);
                size95 = std::get<5>(p95);
                length95 = std::get<6>(p95);
                width95 = std::get<7>(p95);
                miss95 = std::get<8>(p95);
                distance95 = std::get<9>(p95);
                azwidth95 = std::get<10>(p95);
                alpha95 = std::get<11>(p95);
            }
            image95->Delete();
        }


        // Cherenkov charge retention

        double retention42 = 0.0;
        double retention95 = 0.0;

        if(totalTruthCharge > 0){

            retention42 =
                100.0 *
                signalCharge42 /
                totalTruthCharge;

            retention95 =
                100.0 *
                signalCharge95 /
                totalTruthCharge;
        }


        // Write one row per event

                out << eventNumber << ","
            << triggerPass << ","
            << truthPixels << ","
            << totalTruthCharge << ","

            << cleaned42 << ","
            << signal42 << ","
            << noise42 << ","
            << signalCharge42 << ","
            << retention42 << ","
            << meanx42 << ","
            << stdx42 << ","
            << meany42 << ","
            << stdy42 << ","
            << phi42 << ","
            << size42 << ","
            << length42 << ","
            << width42 << ","
            << miss42 << ","
            << distance42 << ","
            << azwidth42 << ","
            << alpha42 << ","

            << cleaned95 << ","
            << signal95 << ","
            << noise95 << ","
            << signalCharge95 << ","
            << retention95 << ","
            << meanx95 << ","
            << stdx95 << ","
            << meany95 << ","
            << stdy95 << ","
            << phi95 << ","
            << size95 << ","
            << length95 << ","
            << width95 << ","
            << miss95 << ","
            << distance95 << ","
            << azwidth95 << ","
            << alpha95
            << "\n";

        processed++;

        if(processed % 100 == 0){

            std::cout
                << "Processed "
                << processed
                << " / "
                << eventIDs.size()
                << std::endl;
        }
    }


    out.close();


    gCapturePixelTruth = oldCapture;
    gApplyCleaning = oldCleaning;
    gAddNSB = oldNSB;

    setCleaningThresholds(
        oldImageThr,
        oldBorderThr
    );


    std::cout << "Finished." << std::endl;

    std::cout
        << "Events written: "
        << processed
        << std::endl;

    std::cout
        << "Saved: "
        << outfile
        << std::endl;
}
struct NoiseComparisonPair
{
    int pairID;
    double targetNoise;
    double actualNoise;
    double imageThr;
    double borderThr;
};


std::vector<NoiseComparisonPair>
loadNoiseComparisonPairs(
    const std::string& filename
)
{
    std::vector<NoiseComparisonPair> pairs;

    std::ifstream in(filename);

    if(!in.is_open()){
        std::cout
            << "Could not open pair file: "
            << filename
            << std::endl;

        return pairs;
    }

    std::string line;

    // Skip header
    std::getline(in, line);

    while(std::getline(in, line))
    {
        if(line.empty()){
            continue;
        }

        std::stringstream ss(line);

        std::string value;

        NoiseComparisonPair p;

        std::getline(ss, value, ',');
        p.pairID = std::stoi(value);

        std::getline(ss, value, ',');
        p.targetNoise = std::stod(value);

        std::getline(ss, value, ',');
        p.actualNoise = std::stod(value);

        std::getline(ss, value, ',');
        p.imageThr = std::stod(value);

        std::getline(ss, value, ',');
        p.borderThr = std::stod(value);

        pairs.push_back(p);
    }

    in.close();

    return pairs;
}


void runProtonNoisyVsNoNoise(
    const std::string& pairFile,
    const std::string& outfile,
    int fileID
)
{
    if(!f || !t){

        std::cout
            << "No ROOT file loaded. Run readFile() first."
            << std::endl;

        return;
    }
// Four threshold pairs requested for proton Hillas comparison
std::vector<NoiseComparisonPair> settings = {
    {1, NAN, NAN, 5.6, 2.8},
    {2, NAN, NAN, 6.4, 3.2},
    {3, NAN, NAN, 7.4, 4.0},
    {4, NAN, NAN, 6.0, 1.0}
};
    std::cout
        << "Selected threshold pairs: "
        << settings.size()
        << std::endl;

    if(settings.empty()){

        std::cout
            << "ERROR: No threshold pairs."
            << std::endl;

        return;
    }

    Bool_t oldAddDirectory =
        TH1::AddDirectoryStatus();

    TH1::AddDirectory(kFALSE);

    bool oldCapture =
        gCapturePixelTruth;

    bool oldDraw =
        gDrawImages;

    bool oldCleaning =
        gApplyCleaning;

    bool oldNSB =
        gAddNSB;

    double oldImageThr =
        gImageThreshold;

    double oldBorderThr =
        gBorderThreshold;

    gDrawImages = false;

    // Normal noisy simulation
    gAddNSB = true;

    std::ofstream out(outfile);

    if(!out.is_open()){

        std::cout
            << "Could not open output file: "
            << outfile
            << std::endl;

        TH1::AddDirectory(oldAddDirectory);

        return;
    }

    out
        << "file_id,"
        << "event,"
        << "telescope,"
        << "pair_id,"
        << "target_noise_percent,"
        << "actual_noise_percent,"
        << "image_threshold,"
        << "border_threshold,"

        << "noisy_survived,"
        << "nonoise_survived,"
        << "both_survived,"

        << "noisy_npixel,"
        << "nonoise_npixel,"

        << "noisy_meanx,"
        << "nonoise_meanx,"
        << "noisy_stdx,"
        << "nonoise_stdx,"
        << "noisy_meany,"
        << "nonoise_meany,"
        << "noisy_stdy,"
        << "nonoise_stdy,"
        << "noisy_phi,"
        << "nonoise_phi,"
        << "noisy_size,"
        << "nonoise_size,"
        << "noisy_length,"
        << "nonoise_length,"
        << "noisy_width,"
        << "nonoise_width,"
        << "noisy_miss,"
        << "nonoise_miss,"
        << "noisy_distance,"
        << "nonoise_distance,"
        << "noisy_azwidth,"
        << "nonoise_azwidth,"
        << "noisy_alpha,"
        << "nonoise_alpha,"

        << "signal_pixels_kept,"
        << "noise_only_pixels_kept,"
        << "event_noise_pixel_fraction_percent,"
        << "S_retained_true_cherenkov_ADU,"
        << "B_abs_noise_charge_ADU"
        << "\n";

    std::vector<int> events =
         getManualUniqueEvents_thresholdscan();

    int triggeredEvents = 0;

    for(size_t ie = 0;
        ie < events.size();
        ie++)
    {
        int eventNumber =
            events[ie];

        // capture the signal before NSB/electronics,
        gCapturePixelTruth = true;
        gApplyCleaning = false;

        r->SetSeed(seed);

        TH2D* raw =
            telEvent(
                1,
                eventNumber
            );

        if(!raw || !gTruthValid){

            if(raw){
                raw->Delete();
            }

            continue;
        }

        bool triggered =
            raw->GetSumOfWeights() != 0;

        if(!triggered){

            raw->Delete();

            continue;
        }

        triggeredEvents++;

        auto truthPE =
            gTruthPE;

        auto truthADU =
            gTruthADU;

        // Base image containing only Cherenkov signal:
        // no NSB and no electronics
        TH2D* noNoiseBase =
            (TH2D*)raw->Clone(
                Form(
                    "nonoise_file%d_event%d",
                    fileID,
                    eventNumber
                )
            );

        noNoiseBase->Reset();

        for(int iy = 1;
            iy <= kCameraBins;
            iy++)
        {
            for(int ix = 1;
                ix <= kCameraBins;
                ix++)
            {
                int index =
                    (iy - 1) *
                    kCameraBins +
                    (ix - 1);

                noNoiseBase->SetBinContent(
                    ix,
                    iy,
                    truthADU[index]
                );
            }
        }

        double nan =
            std::numeric_limits<double>::
            quiet_NaN();

        for(size_t iset = 0;
            iset < settings.size();
            iset++)
        {
            gImageThreshold =
                settings[iset].imageThr;

            gBorderThreshold =
                settings[iset].borderThr;

            // preserve the same repeated-seeding method
            gCapturePixelTruth = false;
            gApplyCleaning = true;
            gAddNSB = true;

            r->SetSeed(seed);

            TH2D* noisy =
                telEvent(
                    1,
                    eventNumber
                );

            bool noisySurvived =
                noisy &&
                noisy->GetSumOfWeights() != 0;

            // No-noise side:
            // same event and EXACT SAME cleaning thresholds
            TH2D* noNoiseInput =
                (TH2D*)noNoiseBase->Clone(
                    Form(
                        "nonoise_clean_file%d_event%d_pair%d",
                        fileID,
                        eventNumber,
                        settings[iset].pairID
                    )
                );

            TH2D* noNoise =
                clean(
                    noNoiseInput,
                    1
                );

            bool noNoiseSurvived =
                noNoise &&
                noNoise->GetSumOfWeights() != 0;

            bool bothSurvived =
                noisySurvived &&
                noNoiseSurvived;

            int noisyNpixel = 0;
            int noNoiseNpixel = 0;

            int signalPixelsKept = 0;
            int noiseOnlyPixelsKept = 0;
            double S = 0.0;
            double B = 0.0;
            double noisyMeanX = nan;
            double noisyStdX = nan;
            double noisyMeanY = nan;
            double noisyStdY = nan;
            double noisyPhi = nan;
            double noisySize = nan;
            double noisyLength = nan;
            double noisyWidth = nan;
            double noisyMiss = nan;
            double noisyDistance = nan;
            double noisyAzwidth = nan;
            double noisyAlpha = nan;

            double noNoiseMeanX = nan;
            double noNoiseStdX = nan;
            double noNoiseMeanY = nan;
            double noNoiseStdY = nan;
            double noNoisePhi = nan;
            double noNoiseSize = nan;
            double noNoiseLength = nan;
            double noNoiseWidth = nan;
            double noNoiseMiss = nan;
            double noNoiseDistance = nan;
            double noNoiseAzwidth = nan;
            double noNoiseAlpha = nan;

            if(noisySurvived){

                for(int iy = 1;
                    iy <= kCameraBins;
                    iy++)
                {
                    for(int ix = 1;
                        ix <= kCameraBins;
                        ix++)
                    {
                        int index =
                            (iy - 1) *
                            kCameraBins +
                            (ix - 1);

                        double charge =
                            noisy->GetBinContent(
                                ix,
                                iy
                            );

                        if(charge == 0){
                            continue;
                        }

                        noisyNpixel++;

                        if(truthPE[index] > 0){
                            signalPixelsKept++;
                            S += truthADU[index];
                        }
                        else{
                            noiseOnlyPixelsKept++;
                            B += std::abs(charge);
                        }
                    }
                }

                if(noisyNpixel >= 3){

                    auto p =
                        parameterize(noisy);

                    noisyMeanX =
                        std::get<0>(p);

                    noisyStdX =
                        std::get<1>(p);

                    noisyMeanY =
                        std::get<2>(p);

                    noisyStdY =
                        std::get<3>(p);

                    noisyPhi =
                        std::get<4>(p);

                    noisySize =
                        std::get<5>(p);

                    noisyLength =
                        std::get<6>(p);

                    noisyWidth =
                        std::get<7>(p);

                    noisyMiss =
                        std::get<8>(p);

                    noisyDistance =
                        std::get<9>(p);

                    noisyAzwidth =
                        std::get<10>(p);

                    noisyAlpha =
                        std::get<11>(p);
                }
            }

            if(noNoiseSurvived){

                for(int iy = 1;
                    iy <= kCameraBins;
                    iy++)
                {
                    for(int ix = 1;
                        ix <= kCameraBins;
                        ix++)
                    {
                        double charge =
                            noNoise->GetBinContent(
                                ix,
                                iy
                            );

                        if(charge != 0){
                            noNoiseNpixel++;
                        }
                    }
                }

                if(noNoiseNpixel >= 3){

                    auto p =
                        parameterize(noNoise);

                    noNoiseMeanX =
                        std::get<0>(p);

                    noNoiseStdX =
                        std::get<1>(p);

                    noNoiseMeanY =
                        std::get<2>(p);

                    noNoiseStdY =
                        std::get<3>(p);

                    noNoisePhi =
                        std::get<4>(p);

                    noNoiseSize =
                        std::get<5>(p);

                    noNoiseLength =
                        std::get<6>(p);

                    noNoiseWidth =
                        std::get<7>(p);

                    noNoiseMiss =
                        std::get<8>(p);

                    noNoiseDistance =
                        std::get<9>(p);

                    noNoiseAzwidth =
                        std::get<10>(p);

                    noNoiseAlpha =
                        std::get<11>(p);
                }
            }

            double eventNoiseFraction =
                nan;

            if(noisyNpixel > 0){

                eventNoiseFraction =
                    100.0 *
                    noiseOnlyPixelsKept /
                    noisyNpixel;
            }
           
            // Minimum 3-pixel requirement for valid Hillas images
            noisySurvived = (noisyNpixel >= 3);
            noNoiseSurvived = (noNoiseNpixel >= 3);
            bothSurvived = noisySurvived && noNoiseSurvived;

            out
                << fileID << ","
                << eventNumber << ","
                << 1 << ","
                << settings[iset].pairID << ","
                << settings[iset].targetNoise << ","
                << settings[iset].actualNoise << ","
                << settings[iset].imageThr << ","
                << settings[iset].borderThr << ","

                << noisySurvived << ","
                << noNoiseSurvived << ","
                << bothSurvived << ","

                << noisyNpixel << ","
                << noNoiseNpixel << ","

                << noisyMeanX << ","
                << noNoiseMeanX << ","
                << noisyStdX << ","
                << noNoiseStdX << ","
                << noisyMeanY << ","
                << noNoiseMeanY << ","
                << noisyStdY << ","
                << noNoiseStdY << ","
                << noisyPhi << ","
                << noNoisePhi << ","
                << noisySize << ","
                << noNoiseSize << ","
                << noisyLength << ","
                << noNoiseLength << ","
                << noisyWidth << ","
                << noNoiseWidth << ","
                << noisyMiss << ","
                << noNoiseMiss << ","
                << noisyDistance << ","
                << noNoiseDistance << ","
                << noisyAzwidth << ","
                << noNoiseAzwidth << ","
                << noisyAlpha << ","
                << noNoiseAlpha << ","

                << signalPixelsKept << ","
                << noiseOnlyPixelsKept << ","
                << eventNoiseFraction << ","
                << S << ","
                << B
                << "\n";

            if(noisy){
                noisy->Delete();
            }

            if(noNoise){
                noNoise->Delete();
            }
        }

        noNoiseBase->Delete();
        raw->Delete();

        if(triggeredEvents % 25 == 0){

            std::cout
                << "Triggered events processed: "
                << triggeredEvents
                << std::endl;
        }
    }

    out.close();

    gCapturePixelTruth =
        oldCapture;

    gDrawImages =
        oldDraw;

    gApplyCleaning =
        oldCleaning;

    gAddNSB =
        oldNSB;

    gImageThreshold =
        oldImageThr;

    gBorderThreshold =
        oldBorderThr;

    TH1::AddDirectory(
        oldAddDirectory
    );

    std::cout
        << "Finished."
        << std::endl;

    std::cout
        << "Triggered events processed: "
        << triggeredEvents
        << std::endl;

    std::cout
        << "Selected threshold pairs: "
        << settings.size()
        << std::endl;

    std::cout
        << "Saved: "
        << outfile
        << std::endl;
}

