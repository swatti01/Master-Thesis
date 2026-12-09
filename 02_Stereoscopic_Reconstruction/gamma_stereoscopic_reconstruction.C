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

#include "iostream"
#include "fstream"
#include <array>
#include <map>
#include <set>
#include <vector>
#include <cmath>
#include <limits>
#include <TSystem.h>
#include <sstream>
/* dmod(A,B) - A modulo B (double) */
// from VASlamac.h
#define dmod(A,B) ((B)!=0.0?((A)*(B)>0.0?(A)-(B)*floor((A)/(B))\
							 :(A)+(B)*floor(-(A)/(B))):(A))

// Random seed
int seed = 200;
TRandom3 *r = new TRandom3(seed);
bool gAddNSB = true;
bool gAddNoise = true;
bool gGaussianOnlyNoise = true;
// Root file
TFile *f;
TTree *t;
int Ntel;

// Fixed telescope pointing (GrOptics definition)
// float fTel_Zenith = 20;
// float fTel_Azimuth = 180;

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

// unit conversion
// Pixel-dependent photoelectron-to-ADU conversion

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

int getPeToADUTableIndex(int binX, int binY)
{
    return (binY - 1) * kCameraBins + (binX - 1);
}

void initialisePeToADUTable(int telNumber)
{
    if(gPeToADUTables.count(telNumber) != 0){
        return;
    }

    PeToADUTable table{};

    TRandom3 gainRandom(24680 + 1000 * telNumber);

    for(int binX = 1; binX <= kCameraBins; binX++){
        for(int binY = 1; binY <= kCameraBins; binY++){

            double gain = -1.0;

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

void convertPhotoelectronsToADU(
    TH2D* image,
    int telNumber
)
{
    for(int binX = 1; binX <= image->GetNbinsX(); binX++){
        for(int binY = 1; binY <= image->GetNbinsY(); binY++){

            int bin = image->GetBin(binX, binY);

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

bool passesTwoPixelTrigger(
    TH2D* image,
    int telNumber
)
{
    int npixtrigq1 = 0;
    int npixtrigq2 = 0;
    int npixtrigq3 = 0;
    int npixtrigq4 = 0;

    for(int binX = 1; binX <= kCameraBins; binX++){
        for(int binY = 1; binY <= kCameraBins; binY++){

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
// Threshold values used by clean()
// These will be changed automatically during the threshold scan
double gImageThreshold  = 4.0;
double gBorderThreshold = 2.0;

// Switch off drawing during threshold scans, otherwise ROOT will be very slow
bool gDrawImages = true;
bool gApplyCleaning = true;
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
std::tuple<double,double> spread(double positionX, double positionY){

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
    if(gPedvarTables.count(telNumber) != 0){
        return;
    }

    PedvarTable table{};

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

TH2D* clean(TH2D* image, int telNumber){
    // threshold cleaning for image pixels

    double imageThreshold  = gImageThreshold;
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
            double pedvarSize =
    getPixelPedvar(telNumber, i, j);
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
    double az = t->GetV2()[0];
    //CORSIKA to GrOptics
    az=TMath::RadToDeg()*redang(M_PI - redang(TMath::DegToRad()*az - M_PI));
    az=az + fMag_Dec; // unrotate array to correct for magnetic declination, ARRANG
    double ze = t->GetV3()[0];
    // double az = fTel_Azimuth;
    // double ze = fTel_Zenith;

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
   
  double prmAz = 0.0;
double prmZe = 0.0;

if (NCp > 0) { 
    prmAz = TMath::DegToRad()*t->GetV3()[0];
    prmAz = redang(M_PI - redang(prmAz - M_PI)); // CORSIKA to GrOptics
    prmZe = TMath::DegToRad()*t->GetV4()[0];
  } 
 // double telAz = prmAz;
    double telAz = prmAz;
    double telZe = prmZe;

    // double telAz = fTel_Azimuth;
    // double telZe = fTel_Zenith;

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
    double magDecRad = -fMag_Dec*TMath::DegToRad();
    // fill image
    TH2D* image = new TH2D(Form("T%d",telNumber), Form("T%d",telNumber), 32, -4.95, 4.95, 32, -4.95, 4.95);
    for(int i=0; i<NCp; i++){
        double xcos_s = -cy[i]*cos(magDecRad) + cx[i]*sin(magDecRad);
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
        if (std::isnan(x) || std::isnan(y)) continue;
        // sign flip telescope coordinates to camera coordinates: y-> -1*y
            // via GrOptics README:
                // "For historical reasons, the camera coordinate system's y axis
                //  is a reflection of the y-axis of the telescope coordinate"
    
        // okay but in GrOptics this turns into x-> -1*x, so is the reflection ON the y-axis, and not that the y coordinate is reflected? i.e. x-> -1*x???
        // https://github.com/groptics/GrOptics/blob/8fccd40fb8141f420c7e395626a623fd3baf7555/src/GArrayTel.cpp#L192

        image->Fill(-1*x,y,1.0); 
    }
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

    // 2-pixel trigger in quadrants
    // 2-pixel trigger using the fixed pixel-dependent gain table
bool trig = passesTwoPixelTrigger(image, telNumber);


    if(trig==false){
    image->Reset();
}
else{
   if(gApplyCleaning){
        image = clean(image, telNumber);
    } 

    if(gDrawImages){
        image->Draw("COLZ");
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

// Threshold scan functions

#include <set>

// Get the unique event numbers from the ROOT tree
std::vector<int> getUniqueEventNumbersForScan()
{
    std::vector<int> events;

    if(!t){
        std::cout << "No tree loaded. Run readFile(\"file.root\") first." << std::endl;
        return events;
    }

    std::set<int> uniqueEvents;

    // Important for large trees
    t->SetEstimate(1000000);

    Long64_t nSelected = t->Draw("eventNumber", "", "goff");
    double* eventVals = t->GetV1();

    for(Long64_t i = 0; i < nSelected; i++){
        uniqueEvents.insert((int)eventVals[i]);
    }

    for(auto ev : uniqueEvents){
        events.push_back(ev);
    }

    std::cout << "Found " << events.size() << " unique events." << std::endl;

    return events;
}


// Count surviving cleaned telescope images for one threshold pair
int countSurvivingImages(double imageThr, double borderThr)
{
    if(!f || !t){
        std::cout << "No file loaded. Run readFile(\"file.root\") first." << std::endl;
        return 0;
    }

    // Set thresholds for clean()
    gImageThreshold  = imageThr;
    gBorderThreshold = borderThr;

    // Reset random seed so each threshold pair sees the same noise sequence
    // This makes the comparison fairer
    r->SetSeed(seed);
    // Do not draw every image during scan
    bool oldDrawSetting = gDrawImages;
    gDrawImages = false;

    int nSurvivingImages = 0;

    std::vector<int> events = getUniqueEventNumbersForScan();

    for(size_t ie = 0; ie < events.size(); ie++){
        int eventNumber = events[ie];

        for(int tel = 1; tel <= Ntel; tel++){
            TH2D* image = telEvent(tel, eventNumber);

            // In clean(), images with fewer than 3 pixels are reset.
            // So non-empty image = surviving cleaned telescope image.
            if(image && image->GetSumOfWeights() != 0){
                nSurvivingImages++;
            }

            if(image){
                image->Delete();
            }
        }
    }

    gDrawImages = oldDrawSetting;

    return nSurvivingImages;
}


// Small threshold scan first
void thresholdScanSmall()
{
    if(!f || !t){
        std::cout << "No file loaded. Run readFile(\"file.root\") first." << std::endl;
        return;
    }

    std::vector<double> imageThresholds  = {2.0, 3.0, 4.0};
    std::vector<double> borderThresholds = {0.0, 1.0, 2.0};

    TH2D* h = new TH2D(
        "h_threshold_scan_small",
        "Threshold Scan Small Test;Image threshold (pedvar units);Border threshold (pedvar units);N images",
        3, 1.5, 4.5,
        3, -0.5, 2.5
    );

    std::ofstream out("threshold_scan_small_results.csv");
    out << "image_threshold,border_threshold,n_images\n";

    for(double imageThr : imageThresholds){
        for(double borderThr : borderThresholds){

            if(borderThr > imageThr + 1e-9) continue;

            int nImages = countSurvivingImages(imageThr, borderThr);

            int binX = h->GetXaxis()->FindBin(imageThr);
            int binY = h->GetYaxis()->FindBin(borderThr);
            h->SetBinContent(binX, binY, nImages);

            out << imageThr << ","
                << borderThr << ","
                << nImages << "\n";

            std::cout << "image threshold = " << imageThr
                      << ", border threshold = " << borderThr
                      << ", surviving images = " << nImages
                      << std::endl;
        }
    }

    out.close();

    TCanvas* c = new TCanvas("c_threshold_scan_small", "Threshold Scan Small", 900, 700);
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kViridis);

    h->Draw("COLZ TEXT");

    c->SaveAs("threshold_scan_small_test.png");
    c->SaveAs("threshold_scan_small_test.pdf");

    std::cout << std::endl;
    std::cout << "Saved: threshold_scan_small_test.png" << std::endl;
    std::cout << "Saved: threshold_scan_small_test.pdf" << std::endl;
    std::cout << "Saved: threshold_scan_small_results.csv" << std::endl;
}


// Full threshold scan 
void thresholdScanFull()
{
    if(!f || !t){
        std::cout << "No file loaded. Run readFile(\"file.root\") first." << std::endl;
        return;
    }

    double thrMin = 0.0;
    double thrMax = 5.0;
    double step   = 0.2;

    int nBins = int((thrMax - thrMin) / step) + 1;

    TH2D* h = new TH2D(
        "h_threshold_scan_full",
        "Threshold Optimization;Image threshold (pedvar units);Border threshold (pedvar units);N images",
        nBins, thrMin - step/2.0, thrMax + step/2.0,
        nBins, thrMin - step/2.0, thrMax + step/2.0
    );

    std::ofstream out("threshold_scan_full_results.csv");
    out << "image_threshold,border_threshold,n_images\n";

    for(double imageThr = thrMin; imageThr <= thrMax + 1e-9; imageThr += step){
        for(double borderThr = thrMin; borderThr <= thrMax + 1e-9; borderThr += step){

            if(borderThr > imageThr + 1e-9) continue;

            int nImages = countSurvivingImages(imageThr, borderThr);

            int binX = h->GetXaxis()->FindBin(imageThr);
            int binY = h->GetYaxis()->FindBin(borderThr);
            h->SetBinContent(binX, binY, nImages);

            out << imageThr << ","
                << borderThr << ","
                << nImages << "\n";

            std::cout << "image threshold = " << imageThr
                      << ", border threshold = " << borderThr
                      << ", surviving images = " << nImages
                      << std::endl;
        }
    }

    out.close();

    TCanvas* c = new TCanvas("c_threshold_scan_full", "Threshold Scan Full", 950, 800);
    c->SetRightMargin(0.15);

    gStyle->SetOptStat(0);
    gStyle->SetPalette(kViridis);

    h->Draw("COLZ");

    // Draw diagonal line: border threshold = image threshold
    TLine* diagonal = new TLine(thrMin, thrMin, thrMax, thrMax);
    diagonal->SetLineColor(kBlack);
    diagonal->SetLineWidth(2);
    diagonal->Draw("SAME");

    // Add percentage contour lines
    double maxImages = h->GetMaximum();

    if(maxImages > 0){
        TH2D* hPercent = (TH2D*)h->Clone("h_threshold_percent");
        hPercent->Scale(100.0 / maxImages);

        double levels[5] = {60, 70, 80, 90, 99};
        hPercent->SetContour(5, levels);
        hPercent->SetLineColor(kBlack);
        hPercent->SetLineWidth(2);
        hPercent->Draw("CONT3 SAME");
    }

    c->SaveAs("threshold_optimization_root.png");
    c->SaveAs("threshold_optimization_root.pdf");

    std::cout << std::endl;
    std::cout << "Saved: threshold_optimization_root.png" << std::endl;
    std::cout << "Saved: threshold_optimization_root.pdf" << std::endl;
    std::cout << "Saved: threshold_scan_full_results.csv" << std::endl;
}

void thresholdScanOneRootOneImageThr(
    std::string rootfile,
    int fileID,
    int imageJobID,
    double thrMin = 0.0,
    double thrMax = 20.0,
    double step   = 0.5,
    std::string outdir = "threshold_scan_gamma_0to20_step0p5_parts"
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

    std::cout << std::endl;
    std::cout << "Running threshold scan partial job" << std::endl;
    std::cout << "fileID = " << fileID << std::endl;
    std::cout << "rootfile = " << rootfile << std::endl;
    std::cout << "imageJobID = " << imageJobID << std::endl;
    std::cout << "image threshold = " << imageThr << std::endl;
    std::cout << "Output = " << outfile << std::endl;
    std::cout << "========================================" << std::endl;

    for(double borderThr = thrMin; borderThr <= thrMax + 1e-9; borderThr += step){

        if(borderThr > imageThr + 1e-9) continue;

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
void paramCSV(bool reconstruct=false){

    // check a file is loaded before trying to read data
    if(!f){
        std::cout << "No file loaded" << std::endl;
        return;
    }

    // openfile
    std::ofstream datafile;
    std::string output = f->GetName();
    output = output.substr(0,output.size()-5)+".threshold_clean.csv";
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
    int start = (int)t->GetV1()[0];
    int stop  = (int)t->GetV1()[N-1];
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
        double az = t->GetV2()[0];
        // CORSIKA to GrOptics
        az=TMath::RadToDeg()*redang(M_PI - redang(TMath::DegToRad()*az - M_PI));
        az=az + fMag_Dec; // unrotate array to correct for magnetic declination, ARRANG
        double ze = t->GetV3()[0];
        // double az = fTel_Azimuth;
        // double ze = fTel_Zenith;
        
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
    double telAz = prmAz; 
    double telZe = prmZe;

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
    double magDecRad = -fMag_Dec*TMath::DegToRad();

    TH2D* image = new TH2D("Only Cherenkov Photons", "Only Cherenkov Photons", 32, -4.95, 4.95, 32, -4.95, 4.95);
    
    // fill image
    for(int i=0; i<NCp; i++){
        double xcos_s = -cy[i]*cos(magDecRad) + cx[i]*sin(magDecRad);
        double ycos_s = cx[i]*cos(magDecRad) + cy[i]*sin(magDecRad);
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

        image->Fill(-1*x,y,1.0); 
    }
    // Convert photoelectrons to ADU using the fixed
    // pixel-dependent gain table (9.8 ± 1.3 ADU/p.e.)
    convertPhotoelectronsToADU(image, telNumber);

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
   bool trig = passesTwoPixelTrigger(image, telNumber);
    if(!trig){
        image->Reset();
    } else {
        image = clean(image, telNumber);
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

            // sign flip ground->sky
            tmp->Fill(x,-1*y,1.0);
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

        // apply cleaning
         convertPhotoelectronsToADU(tmp, i + 1);

 
        tmp = addNSB(tmp);
        tmp = addElectronics(tmp);

        // trigger threshold

       bool trig = passesTwoPixelTrigger(tmp, i + 1);

if(!trig){
    tmp->Reset();
}else{
    tmp = clean(tmp, i + 1);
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


void saveImageMatrixCSV(TH2D* image, std::string filename)
{
    std::ofstream out(filename);

    int binsX = image->GetNbinsX();
    int binsY = image->GetNbinsY();

    for(int j = 1; j <= binsY; j++){
        for(int i = 1; i <= binsX; i++){
            out << image->GetBinContent(i, j);
            if(i < binsX) out << ",";
        }
        out << "\n";
    }

    out.close();
}


TH2D* makeNoiseOnlyImage(std::string name)
{
    TH2D* image = new TH2D(
        name.c_str(),
        name.c_str(),
        32, -4.95, 4.95,
        32, -4.95, 4.95
    );

    int Nbins = image->GetNcells();

    for(int i = 1; i <= Nbins; i++){

    if(!gGaussianOnlyNoise && gAddNSB){
        image->AddBinContent(i, (double)r->Poisson(1));
    }

    image->AddBinContent(i, (double)r->Gaus(0, 10.0));
}
    return image;
}


void exportGammaContourExampleImages(
    std::string rootfile,
    int eventNumber,
    int telNumber,
    std::string outdir = "gamma_example_matrices"
)
{
    readFile(rootfile);

    gDrawImages = false;

    // Selected points from your gamma contours 
    std::vector<std::string> levels = {
    "9999", "9999", "9999", "9996", "9996", "9996", "9993", "9993", "9993"
};

    std::vector<double> imageThr = {
    10.50, 7.00, 4.00, 10.50, 7.00, 4.50, 10.50, 7.50, 4.50
};

    std::vector<double> borderThr = {
    1.50, 1.59, 1.76, 1.68, 1.85, 2.18, 1.85, 2.08, 2.44
};
    // Raw shower image: noise added, trigger applied, not cleaned
    r->SetSeed(seed);
    gApplyCleaning = false;

    TH2D* rawShower = telEvent(telNumber, eventNumber);
    saveImageMatrixCSV(rawShower, outdir + "/shower_raw.csv");
    rawShower->Delete();

    // Cleaned shower images
    gApplyCleaning = true;

    for(size_t k = 0; k < imageThr.size(); k++){
        r->SetSeed(seed);

        gImageThreshold  = imageThr[k];
        gBorderThreshold = borderThr[k];

        TH2D* image = telEvent(telNumber, eventNumber);

        int indexWithinLevel = (k % 3) + 1;

        std::string filename = Form(
            "%s/shower_%s_%d.csv",
            outdir.c_str(),
            levels[k].c_str(),
            indexWithinLevel
        );

        saveImageMatrixCSV(image, filename);
        image->Delete();
    }

    r->SetSeed(seed);

    TH2D* rawNoise = makeNoiseOnlyImage("raw_noise");
    saveImageMatrixCSV(rawNoise, outdir + "/noise_raw.csv");

    // Cleaned noise images
    for(size_t k = 0; k < imageThr.size(); k++){

        gImageThreshold  = imageThr[k];
        gBorderThreshold = borderThr[k];

        TH2D* noiseClone = (TH2D*)rawNoise->Clone();

        TH2D* cleanedNoise = clean(noiseClone, telNumber);

        int indexWithinLevel = (k % 3) + 1;

        std::string filename = Form(
            "%s/noise_%s_%d.csv",
            outdir.c_str(),
            levels[k].c_str(),
            indexWithinLevel
        );

        saveImageMatrixCSV(cleanedNoise, filename);
        cleanedNoise->Delete();
    }

    rawNoise->Delete();

    gApplyCleaning = true;
    gDrawImages = true;

    std::cout << "Saved example matrices in: " << outdir << std::endl;
}
void exportPixelTruth95(int eventNumber, int telNumber, bool addNSB = true)
{
    bool oldCapture = gCapturePixelTruth;
    bool oldDraw = gDrawImages;
    bool oldCleaning = gApplyCleaning;
    bool oldNSB = gAddNSB;

    double oldImageThr = gImageThreshold;
    double oldBorderThr = gBorderThreshold;

    gCapturePixelTruth = true;
    gDrawImages = false;
    gAddNSB = addNSB;

    r->SetSeed(seed);
    gApplyCleaning = false;

    TH2D* raw =
        telEvent(telNumber, eventNumber);

    if(!raw || !gTruthValid){

        if(raw){
            raw->Delete();
        }

        std::cout
            << "Failed to capture pixel truth."
            << std::endl;

        return;
    }

    auto truthPE = gTruthPE;
    auto truthADU = gTruthADU;

    std::string rawfile = Form(
        "gamma_event%d_tel%d_raw.csv",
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

    gImageThreshold = 4.0;
    gBorderThreshold = 2.0;

    TH2D* image42 =
        telEvent(telNumber, eventNumber);

    std::string clean42file = Form(
        "gamma_event%d_tel%d_4_2.csv",
        eventNumber,
        telNumber
    );

    saveImageMatrixCSV(
        image42,
        clean42file
    );


    r->SetSeed(seed);

    gImageThreshold = 7.4;
    gBorderThreshold = 4.0;

    TH2D* image95 =
        telEvent(telNumber, eventNumber);

    std::string clean95file = Form(
        "gamma_event%d_tel%d_7p4_4p0.csv",
        eventNumber,
        telNumber
    );

    saveImageMatrixCSV(
        image95,
        clean95file
    );


    std::string filename = Form(
        "gamma_event%d_tel%d_pixel_truth.csv",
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
    gDrawImages = oldDraw;
    gApplyCleaning = oldCleaning;
    gAddNSB = oldNSB;

    gImageThreshold = oldImageThr;
    gBorderThreshold = oldBorderThr;
}
void runGammaPixelTruthSummary(const std::string& outfile, bool addNSB = true)
{
    bool oldCapture = gCapturePixelTruth;
    bool oldDraw = gDrawImages;
    bool oldCleaning = gApplyCleaning;
    bool oldNSB = gAddNSB;

    double oldImageThr = gImageThreshold;
    double oldBorderThr = gBorderThreshold;

    gDrawImages = false;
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

    // Find all event numbers for telescope 1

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

        // RAW IMAGE
        // Capture the true Cherenkov information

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


        // If the trigger failed, telEvent resets
        // the image, so it contains no pixels.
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


        // CLEANING 4 / 2

        gCapturePixelTruth = false;
        gApplyCleaning = true;

        gImageThreshold = 4.0;
        gBorderThreshold = 2.0;

        r->SetSeed(seed);

        TH2D* image42 =
            telEvent(1, eventNumber);


        int cleaned42 = 0;
        int signal42 = 0;
        int noise42 = 0;

        double signalCharge42 = 0.0;

        double meanx42 = 0.0;
        double stdx42 = 0.0;
        double meany42 = 0.0;
        double stdy42 = 0.0;
        double phi42 = 0.0;
        double size42 = 0.0;
        double length42 = 0.0;
        double width42 = 0.0;
        double miss42 = 0.0;
        double distance42 = 0.0;
        double azwidth42 = 0.0;
        double alpha42 = 0.0;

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

                auto params42 =
                    parameterize(image42);

                meanx42 = std::get<0>(params42);
                stdx42 = std::get<1>(params42);
                meany42 = std::get<2>(params42);
                stdy42 = std::get<3>(params42);
                phi42 = std::get<4>(params42);
                size42 = std::get<5>(params42);
                length42 = std::get<6>(params42);
                width42 = std::get<7>(params42);
                miss42 = std::get<8>(params42);
                distance42 = std::get<9>(params42);
                azwidth42 = std::get<10>(params42);
                alpha42 = std::get<11>(params42);
            }

            image42->Delete();
        }


        // CLEANING 7.4 / 4.0

        gImageThreshold = 7.4;
        gBorderThreshold = 4.0;

        r->SetSeed(seed);

        TH2D* image95 =
            telEvent(1, eventNumber);


        int cleaned95 = 0;
        int signal95 = 0;
        int noise95 = 0;

        double signalCharge95 = 0.0;

        double meanx95 = 0.0;
        double stdx95 = 0.0;
        double meany95 = 0.0;
        double stdy95 = 0.0;
        double phi95 = 0.0;
        double size95 = 0.0;
        double length95 = 0.0;
        double width95 = 0.0;
        double miss95 = 0.0;
        double distance95 = 0.0;
        double azwidth95 = 0.0;
        double alpha95 = 0.0;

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

                auto params95 =
                    parameterize(image95);

                meanx95 = std::get<0>(params95);
                stdx95 = std::get<1>(params95);
                meany95 = std::get<2>(params95);
                stdy95 = std::get<3>(params95);
                phi95 = std::get<4>(params95);
                size95 = std::get<5>(params95);
                length95 = std::get<6>(params95);
                width95 = std::get<7>(params95);
                miss95 = std::get<8>(params95);
                distance95 = std::get<9>(params95);
                azwidth95 = std::get<10>(params95);
                alpha95 = std::get<11>(params95);
            }

            image95->Delete();
        }

        // CHERENKOV CHARGE RETENTION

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


        // WRITE ONE ROW FOR THIS EVENT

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


    // Restore original settings
    gCapturePixelTruth = oldCapture;
    gDrawImages = oldDraw;
    gApplyCleaning = oldCleaning;
    gAddNSB = oldNSB;

    gImageThreshold = oldImageThr;
    gBorderThreshold = oldBorderThr;


    std::cout << std::endl;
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

// S = true Cherenkov charge retained after cleaning
// B = absolute cleaned charge in retained noise-only pixels

void calculateSBForThreshold(
    double imageThr,
    double borderThr,
    const std::string& outfile,
    bool append = false
)
{
    if(!f || !t){
        std::cout
            << "No ROOT file loaded. Run readFile(...) first."
            << std::endl;
        return;
    }



    bool oldCapture  = gCapturePixelTruth;
    bool oldDraw     = gDrawImages;
    bool oldCleaning = gApplyCleaning;
    bool oldNSB      = gAddNSB;

    double oldImageThr  = gImageThreshold;
    double oldBorderThr = gBorderThreshold;


    gDrawImages = false;

    gAddNSB = true;

    gImageThreshold  = imageThr;
    gBorderThreshold = borderThr;



    Long64_t nRows =
        t->Draw(
            "eventNumber",
            "telID==1",
            "goff"
        );

    t->SetEstimate(nRows + 1);

    nRows =
        t->Draw(
            "eventNumber",
            "telID==1",
            "goff"
        );

    std::set<int> eventIDs;

    for(Long64_t i=0; i<nRows; i++){
        eventIDs.insert(
            (int)t->GetV1()[i]
        );
    }


    std::cout
        << "Events found: "
        << eventIDs.size()
        << std::endl;



    long long triggeredEvents = 0;
    long long survivingEvents = 0;

    long long totalTruthPixels = 0;
    long long signalPixelsKept = 0;
    long long noisePixelsKept  = 0;
    long long cleanedPixels    = 0;

    double totalTruthCharge = 0.0;

    // S = retained true Cherenkov charge
    double S = 0.0;

    // B = retained absolute noise-only charge
    double B = 0.0;


    int processed = 0;



    for(int eventNumber : eventIDs){



        gCapturePixelTruth = true;
        gApplyCleaning = false;

        r->SetSeed(seed);

        TH2D* raw =
            telEvent(1, eventNumber);


        if(!raw || !gTruthValid){

            if(raw){
                raw->Delete();
            }

            continue;
        }


        auto truthPE  = gTruthPE;
        auto truthADU = gTruthADU;


        // Check whether this event passed the trigger

        int rawPixels = 0;

        for(int ix=1; ix<=kCameraBins; ix++){

            for(int iy=1; iy<=kCameraBins; iy++){

                if(
                    raw->GetBinContent(ix,iy)
                    != 0
                ){
                    rawPixels++;
                }
            }
        }


        bool triggerPass =(raw->GetSumOfWeights() != 0);


        raw->Delete();


        // Only study triggered events
        if(!triggerPass){
            continue;
        }


        triggeredEvents++;


        // Count original Cherenkov truth

        for(int i=0;
            i<kCameraBins*kCameraBins;
            i++){

            if(truthPE[i] > 0){

                totalTruthPixels++;

                totalTruthCharge +=
                    truthADU[i];
            }
        }



        gCapturePixelTruth = false;
        gApplyCleaning = true;

        gImageThreshold  = imageThr;
        gBorderThreshold = borderThr;

        // Same seed as above for same shower/noise realization.
        r->SetSeed(seed);

        TH2D* cleaned =
            telEvent(1, eventNumber);


        int eventCleanedPixels = 0;


        if(cleaned){

            for(int iy=1;
                iy<=kCameraBins;
                iy++){

                for(int ix=1;
                    ix<=kCameraBins;
                    ix++){

                    double charge =
                        cleaned->GetBinContent(
                            ix,
                            iy
                        );


                    // Pixel removed by cleaning
                    if(charge == 0){
                        continue;
                    }


                    eventCleanedPixels++;
                    cleanedPixels++;


                    int index =
                        (iy-1) *
                        kCameraBins +
                        (ix-1);


                    // SIGNAL PIXEL

                    if(truthPE[index] > 0){

                        signalPixelsKept++;

                        S +=
                            truthADU[index];
                    }


                    // NOISE-ONLY PIXEL

                    else{

                        noisePixelsKept++;

                        // sum absolute noise charge
                        B += std::abs(charge);
                    }
                }
            }


            cleaned->Delete();
        }


        if(eventCleanedPixels > 0){
            survivingEvents++;
        }


        processed++;

        if(processed % 1000 == 0){

            std::cout
                << "Processed "
                << processed
                << " triggered events"
                << std::endl;
        }
    }


    // Calculate summary quantities

    double survivalPercent = 0.0;

    if(triggeredEvents > 0){

        survivalPercent =
            100.0 *
            survivingEvents /
            triggeredEvents;
    }


    double signalPixelRetention = 0.0;

    if(totalTruthPixels > 0){

        signalPixelRetention =
            100.0 *
            signalPixelsKept /
            totalTruthPixels;
    }


    double signalChargeRetention = 0.0;

    if(totalTruthCharge > 0){

        signalChargeRetention =
            100.0 *
            S /
            totalTruthCharge;
    }


    double noisePixelFraction = 0.0;

    if(cleanedPixels > 0){

        noisePixelFraction =
            100.0 *
            noisePixelsKept /
            cleanedPixels;
    }


    double S_over_sqrtB = std::numeric_limits<double>::quiet_NaN();

    if(B > 0){

        S_over_sqrtB =
            S / std::sqrt(B);
    }


    double S_over_sqrtSB = 0.0;

    if((S + B) > 0){

        S_over_sqrtSB =
            S /
            std::sqrt(S + B);
    }


    // summary row

    std::ofstream out;

if(append){
    out.open(
        outfile,
        std::ios::app
    );
}
else{
    out.open(outfile);
}
if(!append){
    out
        << "image_threshold,"
        << "border_threshold,"
        << "triggered_events,"
        << "surviving_events,"
        << "survival_percent,"
        << "truth_pixels,"
        << "signal_pixels_kept,"
        << "signal_pixel_retention_percent,"
        << "noise_pixels_kept,"
        << "noise_pixel_fraction_percent,"
        << "total_truth_charge_ADU,"
        << "S_retained_cherenkov_charge_ADU,"
        << "signal_charge_retention_percent,"
        << "B_abs_noise_charge_ADU,"
        << "S_over_sqrtB,"
        << "S_over_sqrtSplusB"
        << "\n";
}

    out
        << imageThr << ","
        << borderThr << ","
        << triggeredEvents << ","
        << survivingEvents << ","
        << survivalPercent << ","
        << totalTruthPixels << ","
        << signalPixelsKept << ","
        << signalPixelRetention << ","
        << noisePixelsKept << ","
        << noisePixelFraction << ","
        << totalTruthCharge << ","
        << S << ","
        << signalChargeRetention << ","
        << B << ","
        << S_over_sqrtB << ","
        << S_over_sqrtSB
        << "\n";


    out.close();


    // Print result

    std::cout << std::endl;

    std::cout
        << "Threshold = "
        << imageThr
        << " / "
        << borderThr
        << std::endl;

    std::cout
        << "Triggered events = "
        << triggeredEvents
        << std::endl;

    std::cout
        << "Surviving events = "
        << survivingEvents
        << " ("
        << survivalPercent
        << "%)"
        << std::endl;

    std::cout
        << "Cherenkov pixel retention = "
        << signalPixelRetention
        << "%"
        << std::endl;

    std::cout
        << "Cherenkov charge retention = "
        << signalChargeRetention
        << "%"
        << std::endl;

    std::cout
        << "Noise-only pixels retained = "
        << noisePixelsKept
        << std::endl;

    std::cout
        << "Noise-only fraction = "
        << noisePixelFraction
        << "%"
        << std::endl;

    std::cout
        << "S = "
        << S
        << " ADU"
        << std::endl;

    std::cout
        << "B = "
        << B
        << " ADU"
        << std::endl;

    std::cout
        << "S/sqrt(B) = "
        << S_over_sqrtB
        << std::endl;

    std::cout
        << "S/sqrt(S+B) = "
        << S_over_sqrtSB
        << std::endl;

    std::cout
        << "Saved: "
        << outfile
        << std::endl;


    // Restore original settings

    gCapturePixelTruth = oldCapture;
    gDrawImages = oldDraw;
    gApplyCleaning = oldCleaning;
    gAddNSB = oldNSB;

    gImageThreshold  = oldImageThr;
    gBorderThreshold = oldBorderThr;
}

void scanSBThresholdsSmall(
    const std::string& outfile =
        "SB_scan_batch1_small.csv"
)
{
    std::vector<double> imageThresholds = {
        3.0,
        4.0,
        5.0,
        6.0,
        7.0,
        7.4,
        8.0,
        9.0
    };

    std::vector<double> borderThresholds = {
        1.0,
        2.0,
        3.0,
        4.0
    };


    bool firstPoint = true;


    std::cout
        << std::endl;

    std::cout
        << "Starting small S/B threshold scan"
        << std::endl;

    std::cout
        << std::endl;



    for(double imageThr : imageThresholds){

        for(double borderThr : borderThresholds){


            if(borderThr > imageThr){
                continue;
            }


            std::cout << std::endl;

            std::cout
                << "Running "
                << imageThr
                << " / "
                << borderThr
                << std::endl;


            calculateSBForThreshold(
                imageThr,
                borderThr,
                outfile,
                !firstPoint
            );


            firstPoint = false;
        }
    }



    std::cout << std::endl;

    std::cout
        << "Running 6.0 / 4.4"
        << std::endl;


    calculateSBForThreshold(
        6.0,
        4.4,
        outfile,
        true
    );



    std::cout << std::endl;

    std::cout
        << std::endl;

    std::cout
        << "S/B scan finished."
        << std::endl;

    std::cout
        << "Saved all points to: "
        << outfile
        << std::endl;

    std::cout
        << std::endl;
}

void runSBScanOneGammaFile(
    const std::string& rootfile,
    int fileID,
    const std::string& outdir = "SB_gamma_parts"
)
{
    // Create output directory
    gSystem->mkdir(
        outdir.c_str(),
        true
    );


    std::cout << std::endl;

    std::cout
        << "Gamma S/B scan: file "
        << fileID
        << std::endl;

    std::cout
        << "ROOT file: "
        << rootfile
        << std::endl;


    // Load ROOT file
    readFile(rootfile);


    if(!f || !t){

        std::cout
            << "Could not load ROOT file."
            << std::endl;

        return;
    }


    // Output CSV for this ROOT file
    std::string outfile = Form(
        "%s/SB_gamma_file_%04d.csv",
        outdir.c_str(),
        fileID
    );


    // Run threshold scan
    scanSBThresholdsSmall(
        outfile
    );


    std::cout << std::endl;

    std::cout
        << "Finished gamma file "
        << fileID
        << std::endl;

    std::cout
        << "Saved: "
        << outfile
        << std::endl;
}

void scanSBThresholdsFine(
    const std::string& outfile =
        "SB_scan_fine.csv"
)
{
    bool firstPoint = true;

    std::cout << std::endl;

    std::cout
        << "Starting fine S/B threshold scan"
        << std::endl;


    // Image threshold: 3.0 to 9.0 in steps of 0.2
    for(int i = 0; i <= 30; i++){

        double imageThr =
            3.0 + 0.2 * i;


        // Border threshold: 0.0 to 5.0 in steps of 0.2
        for(int j = 0; j <= 25; j++){

            double borderThr =
                0.0 + 0.2 * j;


            if(borderThr > imageThr){
                continue;
            }


            std::cout << std::endl;

            std::cout
                << "Running "
                << imageThr
                << " / "
                << borderThr
                << std::endl;


            calculateSBForThreshold(
                imageThr,
                borderThr,
                outfile,
                !firstPoint
            );


            firstPoint = false;
        }
    }


    std::cout << std::endl;

    std::cout
        << "Fine S/B scan finished."
        << std::endl;

    std::cout
        << "Saved: "
        << outfile
        << std::endl;
}

void runSBFineScanOneGammaFile(
    const std::string& rootfile,
    int fileID,
    const std::string& outdir =
        "SB_gamma_wide_parts"
)
{
    gSystem->mkdir(
        outdir.c_str(),
        true
    );

    std::cout << std::endl;

    std::cout
        << "Wide gamma S/B scan: file "
        << fileID
        << std::endl;

    std::cout
        << "ROOT file: "
        << rootfile
        << std::endl;


    readFile(rootfile);


    if(!f || !t){

        std::cout
            << "Could not load ROOT file."
            << std::endl;

        return;
    }


    std::string outfile = Form(
        "%s/SB_gamma_wide_file_%04d.csv",
        outdir.c_str(),
        fileID
    );


    scanSBThresholdsFine(
        outfile
    );


    std::cout << std::endl;

    std::cout
        << "Finished wide scan for gamma file "
        << fileID
        << std::endl;

    std::cout
        << "Saved: "
        << outfile
        << std::endl;
}

void runGammaImageDistortionFullGrid(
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

    // Prevent ROOT from registering every temporary T1 histogram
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

    // Keep normal simulated noise ON for cleaned images
    gAddNSB = true;

    struct ThresholdPair
    {
        int pairID;
        double imageThr;
        double borderThr;
    };

    std::vector<ThresholdPair> settings;

    int pairID = 0;

    // Image threshold: 3.0 -> 9.0 in steps of 0.2
    // Border threshold: 0.0 -> 5.0 in steps of 0.2
    // Require image threshold > border threshold
    for(int iImage = 0;
        iImage <= 30;
        iImage++)
    {
        double imageThr =
            3.0 + 0.2 * iImage;

        for(int iBorder = 0;
            iBorder <= 25;
            iBorder++)
        {
            double borderThr =
                0.2 * iBorder;

            if(borderThr >= imageThr - 1e-12){
                continue;
            }

            ThresholdPair s;

            s.pairID =
                pairID;

            s.imageThr =
                imageThr;

            s.borderThr =
                borderThr;

            settings.push_back(s);

            pairID++;
        }
    }

    std::cout
        << "Threshold pairs: "
        << settings.size()
        << std::endl;

    std::ofstream out(outfile);

    out
        << "file_id,"
        << "event,"
        << "telescope,"
        << "pair_id,"
        << "image_threshold,"
        << "border_threshold,"
        << "survived,"

        << "truth_npixel,"
        << "truth_meanx,"
        << "truth_stdx,"
        << "truth_meany,"
        << "truth_stdy,"
        << "truth_phi,"
        << "truth_size,"
        << "truth_length,"
        << "truth_width,"
        << "truth_miss,"
        << "truth_distance,"
        << "truth_azwidth,"
        << "truth_alpha,"
        << "truth_charge_ADU,"

        << "clean_npixel,"
        << "clean_meanx,"
        << "clean_stdx,"
        << "clean_meany,"
        << "clean_stdy,"
        << "clean_phi,"
        << "clean_size,"
        << "clean_length,"
        << "clean_width,"
        << "clean_miss,"
        << "clean_distance,"
        << "clean_azwidth,"
        << "clean_alpha,"

        << "signal_pixels_kept,"
        << "noise_only_pixels_kept,"
        << "signal_pixel_retention_percent,"
        << "event_noise_pixel_fraction_percent,"
        << "S_retained_true_cherenkov_ADU,"
        << "cherenkov_charge_retention_percent,"
        << "B_abs_noise_charge_ADU"
        << "\n";

    std::vector<int> events =
        getUniqueEventNumbersForScan();

    int triggeredEvents = 0;

    for(size_t ie = 0;
        ie < events.size();
        ie++)
    {
        int eventNumber =
            events[ie];

        // Capture MC truth before noise
        gCapturePixelTruth = true;
        gApplyCleaning = false;

        // Same random realization for every pass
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

        // Build the no-added-noise reference image
        TH2D* truthImage =
            (TH2D*)raw->Clone(
                Form(
                    "truth_file%d_event%d",
                    fileID,
                    eventNumber
                )
            );

        truthImage->Reset();

        int truthNpixel = 0;

        double truthCharge = 0.0;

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

                double pe =
                    truthPE[index];

                double adu =
                    truthADU[index];

                truthImage->SetBinContent(
                    ix,
                    iy,
                    adu
                );

                if(pe > 0){

                    truthNpixel++;

                    truthCharge +=
                        adu;
                }
            }
        }

        double nan =
            std::numeric_limits<double>::
            quiet_NaN();

        double truthMeanX =
            nan;

        double truthStdX =
            nan;

        double truthMeanY =
            nan;

        double truthStdY =
            nan;

        double truthPhi =
            nan;

        double truthSize =
            nan;

        double truthLength =
            nan;

        double truthWidth =
            nan;

        double truthMiss =
            nan;

        double truthDistance =
            nan;

        double truthAzwidth =
            nan;

        double truthAlpha =
            nan;

        if(truthNpixel >= 3){

            auto truthParams =
                parameterize(
                    truthImage
                );

            truthMeanX =
                std::get<0>(
                    truthParams
                );

            truthStdX =
                std::get<1>(
                    truthParams
                );

            truthMeanY =
                std::get<2>(
                    truthParams
                );

            truthStdY =
                std::get<3>(
                    truthParams
                );

            truthPhi =
                std::get<4>(
                    truthParams
                );

            truthSize =
                std::get<5>(
                    truthParams
                );

            truthLength =
                std::get<6>(
                    truthParams
                );

            truthWidth =
                std::get<7>(
                    truthParams
                );

            truthMiss =
                std::get<8>(
                    truthParams
                );

            truthDistance =
                std::get<9>(
                    truthParams
                );

            truthAzwidth =
                std::get<10>(
                    truthParams
                );

            truthAlpha =
                std::get<11>(
                    truthParams
                );
        }

        // Run every valid threshold pair
        for(size_t iset = 0;
            iset < settings.size();
            iset++)
        {
            gCapturePixelTruth =
                false;

            gApplyCleaning =
                true;

            gImageThreshold =
                settings[iset].imageThr;

            gBorderThreshold =
                settings[iset].borderThr;

            // Reset so every threshold sees
            // the same simulated shower/noise realization
            r->SetSeed(seed);

            TH2D* cleaned =
                telEvent(
                    1,
                    eventNumber
                );

            bool survived =
                cleaned &&
                cleaned->GetSumOfWeights() != 0;

            int cleanNpixel =
                0;

            int signalPixelsKept =
                0;

            int noiseOnlyPixelsKept =
                0;

            double cleanMeanX =
                nan;

            double cleanStdX =
                nan;

            double cleanMeanY =
                nan;

            double cleanStdY =
                nan;

            double cleanPhi =
                nan;

            double cleanSize =
                nan;

            double cleanLength =
                nan;

            double cleanWidth =
                nan;

            double cleanMiss =
                nan;

            double cleanDistance =
                nan;

            double cleanAzwidth =
                nan;

            double cleanAlpha =
                nan;

            double S =
                0.0;

            double B =
                0.0;

            if(survived){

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
                            cleaned->
                            GetBinContent(
                                ix,
                                iy
                            );

                        if(charge == 0){
                            continue;
                        }

                        cleanNpixel++;

                        if(truthPE[index] > 0){

                            signalPixelsKept++;

                            S +=
                                truthADU[index];
                        }
                        else{

                            noiseOnlyPixelsKept++;

                            B +=
                                std::abs(
                                    charge
                                );
                        }
                    }
                }

                if(cleanNpixel >= 3){

                    auto cleanParams =
                        parameterize(
                            cleaned
                        );

                    cleanMeanX =
                        std::get<0>(
                            cleanParams
                        );

                    cleanStdX =
                        std::get<1>(
                            cleanParams
                        );

                    cleanMeanY =
                        std::get<2>(
                            cleanParams
                        );

                    cleanStdY =
                        std::get<3>(
                            cleanParams
                        );

                    cleanPhi =
                        std::get<4>(
                            cleanParams
                        );

                    cleanSize =
                        std::get<5>(
                            cleanParams
                        );

                    cleanLength =
                        std::get<6>(
                            cleanParams
                        );

                    cleanWidth =
                        std::get<7>(
                            cleanParams
                        );

                    cleanMiss =
                        std::get<8>(
                            cleanParams
                        );

                    cleanDistance =
                        std::get<9>(
                            cleanParams
                        );

                    cleanAzwidth =
                        std::get<10>(
                            cleanParams
                        );

                    cleanAlpha =
                        std::get<11>(
                            cleanParams
                        );
                }
            }

            double signalPixelRetention =
                nan;

            if(truthNpixel > 0){

                signalPixelRetention =
                    100.0 *
                    signalPixelsKept /
                    truthNpixel;
            }

            double eventNoiseFraction =
                nan;

            if(cleanNpixel > 0){

                eventNoiseFraction =
                    100.0 *
                    noiseOnlyPixelsKept /
                    cleanNpixel;
            }

            double chargeRetention =
                nan;

            if(truthCharge > 0){

                chargeRetention =
                    100.0 *
                    S /
                    truthCharge;
            }

            out
                << fileID << ","
                << eventNumber << ","
                << 1 << ","
                << settings[iset].pairID << ","
                << settings[iset].imageThr << ","
                << settings[iset].borderThr << ","
                << survived << ","

                << truthNpixel << ","
                << truthMeanX << ","
                << truthStdX << ","
                << truthMeanY << ","
                << truthStdY << ","
                << truthPhi << ","
                << truthSize << ","
                << truthLength << ","
                << truthWidth << ","
                << truthMiss << ","
                << truthDistance << ","
                << truthAzwidth << ","
                << truthAlpha << ","
                << truthCharge << ","

                << cleanNpixel << ","
                << cleanMeanX << ","
                << cleanStdX << ","
                << cleanMeanY << ","
                << cleanStdY << ","
                << cleanPhi << ","
                << cleanSize << ","
                << cleanLength << ","
                << cleanWidth << ","
                << cleanMiss << ","
                << cleanDistance << ","
                << cleanAzwidth << ","
                << cleanAlpha << ","

                << signalPixelsKept << ","
                << noiseOnlyPixelsKept << ","
                << signalPixelRetention << ","
                << eventNoiseFraction << ","
                << S << ","
                << chargeRetention << ","
                << B
                << "\n";

            if(cleaned){
                cleaned->Delete();
            }
        }

        truthImage->Delete();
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
        << "Threshold pairs: "
        << settings.size()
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


void runGammaNoisyVsNoNoise(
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

    std::vector<NoiseComparisonPair> settings =
        loadNoiseComparisonPairs(pairFile);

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
        getUniqueEventNumbersForScan();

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
void runGamma3TelThresholdScan(
    const std::string& pairFile,
    const std::string& outfile,
    int batchID,
    int maxEvents = -1
)
{
    if(!f || !t){
        std::cout << "ERROR: No ROOT file loaded." << std::endl;
        return;
    }

    std::ifstream grid(pairFile);
    if(!grid.is_open()){
        std::cout << "ERROR: Cannot open threshold grid." << std::endl;
        return;
    }

    std::vector<std::pair<double,double>> settings;
    std::string line;

    std::getline(grid, line);

    while(std::getline(grid, line)){
        double imageThr, borderThr;

        if(sscanf(line.c_str(), "%lf,%lf",
                  &imageThr, &borderThr) == 2){
            settings.emplace_back(imageThr, borderThr);
        }
    }

    grid.close();

    if(settings.empty()){
        std::cout << "ERROR: No threshold pairs found." << std::endl;
        return;
    }

    std::ofstream out(outfile);

    if(!out.is_open()){
        std::cout << "ERROR: Cannot create output CSV." << std::endl;
        return;
    }

    out << "Batch,Event,Telescope,ImageThreshold,BorderThreshold,"
        << "Npixel,MeanX,StdX,MeanY,StdY,Phi,Size,Length,Width,"
        << "Miss,Distance,Azwidth,Alpha,"
        << "Az,Ze,Xcore,Ycore,stdP,"
        << "TrueAz,TrueZe,TrueXcore,TrueYcore,TrueEnergy\n";

    out.precision(12);

    bool oldDraw = gDrawImages;
    bool oldCleaning = gApplyCleaning;
    bool oldNSB = gAddNSB;
    bool oldCapture = gCapturePixelTruth;

    double oldImage = gImageThreshold;
    double oldBorder = gBorderThreshold;

    Bool_t oldDirectory = TH1::AddDirectoryStatus();
    TH1::AddDirectory(kFALSE);

    gDrawImages = false;
    gApplyCleaning = true;
    gAddNSB = true;
    gCapturePixelTruth = false;

    t->SetEstimate(1000000);

    std::vector<int> events = getUniqueEventNumbersForScan();
    if(maxEvents > 0 && events.size() > (size_t)maxEvents){
    events.resize(maxEvents);
}
    double nan = std::numeric_limits<double>::quiet_NaN();

    std::cout << "Batch: " << batchID << std::endl;
    std::cout << "Events: " << events.size() << std::endl;
    std::cout << "Threshold pairs: " << settings.size() << std::endl;

    bool success = true;

    for(int eventNumber : events){

        auto condition = Form("eventNumber==%d", eventNumber);

        double TelX[3], TelY[3], TelZ[3];

        int npos = t->Draw(
            "telXpos:telYpos:telZpos", condition, "goff"
        );

        if(npos < 3){
            std::cout << "ERROR: Missing telescope positions for event "
                      << eventNumber << std::endl;
            success = false;
            break;
        }

        for(int i=0; i<3; i++){
            TelX[i] = -t->GetV2()[i];
            TelY[i] = t->GetV1()[i];
            TelZ[i] = t->GetV3()[i];
        }

        if(t->Draw("energy:az:ze", condition, "goff") < 1){
            success = false;
            break;
        }

        double energy = t->GetV1()[0];
        double az = t->GetV2()[0];
        double ze = t->GetV3()[0];

        az = TMath::RadToDeg() *
             redang(M_PI - redang(TMath::DegToRad()*az - M_PI));

        az += fMag_Dec;

        if(t->Draw("xCore:yCore", condition, "goff") < 1){
            success = false;
            break;
        }

        double trueXcore = -t->GetV2()[0];
        double trueYcore = t->GetV1()[0];

        for(size_t iset=0; iset<settings.size(); iset++){

            gImageThreshold = settings[iset].first;
            gBorderThreshold = settings[iset].second;

            // Same repeated-seeding method as final_v2
            r->SetSeed(seed);

            double meanx[3], stdx[3];
            double meany[3], stdy[3];
            double phi[3], phi_rad[3];
            double size[3], length[3], width[3];
            double miss[3], dist[3], azwidth[3], alpha[3];

            int npixel[3];

            for(int i=0; i<3; i++){

                TH2D* image = telEvent(i+1, eventNumber);

                if(!image){
                    success = false;
                    break;
                }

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

                meanx[i] = std::get<0>(params);
                stdx[i] = std::get<1>(params);
                meany[i] = std::get<2>(params);
                stdy[i] = std::get<3>(params);
                phi[i] = std::get<4>(params);

                phi_rad[i] = phi[i]*TMath::DegToRad();

                size[i] = std::get<5>(params);
                length[i] = std::get<6>(params);
                width[i] = std::get<7>(params);
                miss[i] = std::get<8>(params);
                dist[i] = std::get<9>(params);
                azwidth[i] = std::get<10>(params);
                alpha[i] = std::get<11>(params);

                image->Delete();
            }

            if(!success){
                break;
            }

            double recoAz = nan;
            double recoZe = nan;
            double recoX = nan;
            double recoY = nan;
            double recoStdP = nan;

            bool directionOK = reconstruct_direction(
                3, 90-ze, az,
                size, meanx, meany,
                phi_rad, length, width
            );

            if(directionOK){

                recoAz = fShower_Az;
                recoZe = fShower_Ze;

                bool coreOK = reconstruct_core(
                    3,
                    fShower_Xoffset,
                    fShower_Yoffset,
                    90-ze, az,
                    TelX, TelY, TelZ,
                    size, meanx, meany,
                    width, length
                );

                if(coreOK){
                    recoX = fShower_Xcore;
                    recoY = fShower_Ycore;
                    recoStdP = fShower_stdP;
                }
            }

            for(int i=0; i<3; i++){

                out << batchID << ","
                    << eventNumber << ","
                    << i+1 << ","
                    << settings[iset].first << ","
                    << settings[iset].second << ","
                    << npixel[i] << ","
                    << meanx[i] << ","
                    << stdx[i] << ","
                    << meany[i] << ","
                    << stdy[i] << ","
                    << phi[i] << ","
                    << size[i] << ","
                    << length[i] << ","
                    << width[i] << ","
                    << miss[i] << ","
                    << dist[i] << ","
                    << azwidth[i] << ","
                    << alpha[i] << ","
                    << recoAz << ","
                    << recoZe << ","
                    << recoX << ","
                    << recoY << ","
                    << recoStdP << ","
                    << az << ","
                    << ze << ","
                    << trueXcore << ","
                    << trueYcore << ","
                    << energy << "\n";
            }
        }

        if(!success){
            break;
        }
             if(eventNumber % 5 == 0){

    std::ifstream memfile("/proc/self/status");
    std::string memline;

    while(std::getline(memfile, memline)){

        if(memline.find("VmRSS:") == 0){

            std::cout << "Event " << eventNumber
                      << " Memory: " << memline
                      << std::endl;

            break;
        }
    }
}
    }

    out.close();

    gDrawImages = oldDraw;
    gApplyCleaning = oldCleaning;
    gAddNSB = oldNSB;
    gCapturePixelTruth = oldCapture;

    gImageThreshold = oldImage;
    gBorderThreshold = oldBorder;

    TH1::AddDirectory(oldDirectory);

    if(success){
        std::cout << "Three-telescope scan completed." << std::endl;
    }else{
        std::cout << "ERROR: Three-telescope scan incomplete."
                  << std::endl;
    }
}
