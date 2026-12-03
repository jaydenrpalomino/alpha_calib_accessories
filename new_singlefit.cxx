#include <stdio.h>
#include <cstdlib>
#include <iostream>
#include <fstream>
using namespace std;
#include <string>
#include <cmath>     
#include <vector>
#include <string>     // std::string, std::stoi

#include "TROOT.h"
#include "TApplication.h"
#include "TCanvas.h"
#include "TObject.h"
#include "TH1.h"    
#include "TH2.h"    
#include "TH2F.h"    
#include "TF1.h" 
#include "TMinuit.h"   
#include "TMath.h"
#include "TStopwatch.h"
#include "TFile.h"
#include "TString.h"
#include "TFolder.h"



// Declare Functions //
Double_t fitf_linear(Double_t *x, Double_t *par);
Double_t fitf_88y(Double_t *x, Double_t *par);
Double_t compton(Double_t);
vector<int> y_fails;
//  Declare global variables 

//  Define source names
string source_name[4] = {  "y88" ,
			   "na22" ,
			   "co60" ,
                           "PuBe" };
//  Define Gamma Energies

// y88 + na22
Double_t eg[4][2] = { {0.898 , 1.836} ,         //  y88
                      {0.5110 , 1.2745} ,         //  na22
                      {1.173 , 1.333} ,         //  co60
                      {3.928 , 4.4398} };        //  PuBe  {4.440 , 3.929} };

//  Define Compton Energies





Double_t ec[4][2] = { {compton( eg[0][0] ), compton( eg[0][1] )} ,    //  
                      {compton( eg[1][0] ), compton( eg[1][1] )} ,    //  
                      {compton( eg[2][0] ), compton( eg[2][1] )} ,   //  
                      {compton( eg[3][0] ), compton( eg[3][1] )} };   //  
//  Define Relative efficiencies of gammas for a given source

// y88 + na22
Double_t eff[4][2] = { {1.0 , 0.857} ,          // y88
                       {1.0 , 0.679} ,          // na22                  //2018 values {1.0 , 0.679}, 2019 values {1.0 , 0.850}
                       {1.0 , 1.000} ,          // co60 guess--not sim
                       {0.55 , 1.000} };        // PuBe guess--not sim   //2018 values 0.6{0.55 , 1.000}, 2019 values {0.48 , 1.000}


//  Define Branching Ratios

// y88 + na22
Double_t br[4][2] = { {0.94 , 0.99} ,           //  y88
                      {2.00 , 1.00} ,           //  na22
                      {1.00 , 1.00} ,           //  co60
                      {1.00 , 1.00} };          //  PuBe

//  Define useful constants

Double_t  two_pi = 2.*TMath::Pi();




Double_t  root_two_pi = sqrt(two_pi);


// Define Channel Limits on Spectra

Double_t ll[4] = { 1500. ,          //CF       //1500      // y88        // Lower Limit on spectrum 
                   1300. ,           //CF 950         // na22                                          ll na22 2018 last value 950          2019: 878
                   2200. ,                           // co60
		   8000. };                          // Pube                                          ll PuBe                 8000               8000
Double_t ul[4] = { 8000.,           //CF             // y88        // Upper Limit 88Y spectrum
                   6000. ,          //CF  5000       // na22                                          ul na22                 6000               5000
                   5000.,           //CF	     // Co60
		   21000. };                         // PuBe                                          ul PuBe                 21000              19000
Double_t ul_linear[4] = { 2650. ,   //CF             // y88    //2000    // End of Linear Region on 88Y
                          1300. ,    //1100. , //CP   // na22                                          ul_linear na22          900                900
                          2800. ,                    // co60
			  9000. };                   // PuBe                                          ul_linear PuBe          9000               9000
Double_t ll_linear2[4] = { 7600. ,         //7000          // y88        // End of Linear Region on 88Y
                           5500. ,  //4300. ,        // na22                                          ul_linear2 na22         5000               4300
                           4500. ,                   // co60
			   18000. };                 // PuBe                                          ul_linear2 PuBe         18000              18000


//Double_t he_offset = 5400;            // Channel offset from peak find
//Double_t he_width = 3000; //2000;     // Channel width of HE linear

Short_t source = -1;

int rebin_factor = 4;
/*---------------------------------------------------------------------------
  ---------------------------------------------------------------------------*/

int main( int argc, char *argv[] )
{

  // TF1 *fFit_CP[162];

  if ( argc != 3)
    {
      cout << "Must include exactly 1 char argument and 1 integer argument!" 
	   << endl;
      cout << endl;
      cout << "Usage :"<< endl;
      cout << "./" << argv[0] << " source run_num " << endl;
      return 1;
    }
  else
    {
      if ( std::string(argv[1]) == source_name[0] )
	{
	  cout << "Analyzing as 88Y source" << endl;
	  source = 0;
	}
      else if ( std::string(argv[1]) == source_name[1] )
	{
	  cout << "Analyzing as 22Na source" << endl;
	  source = 1;
	}
      else if ( std::string(argv[1]) == source_name[2] )
	{
	  cout << "Analyzing as 60Co source" << endl;
	  source = 2;
	}
      else if ( std::string(argv[1]) == source_name[3] )
	{
	  cout << "Analyzing as PuBe source" << endl;
	  source = 3;
	}
      else
	{
	  cout << "Source not found. " << endl;
	  cout << "Usage :"<< endl;
	  cout << "./" << argv[0] << " source run_num " << endl;
	  cout << "Possible sources: " ;
	  for (uint i=0; i < (sizeof (source_name)/sizeof (source_name[0]));++i) 
	    cout << *(source_name+i) << "  ";
	  cout << endl;
	  return 1;
	}
      /*------------------------------------------------------------------------
	Begin User Edit
	----------------------------------------------------------------------*/

      short first_det=0;
      short last_det=161;
      TString path_to_data ("./root_dir");
      TString his_name ("ADC_");
      
      int nbr_sum_ch = 14;
      int nbr_sum_ch_div_2 = nbr_sum_ch /2;

      /*------------------------------------------------------------------------
	End User Edit
	----------------------------------------------------------------------*/
      
      int int_run_num = atoi(argv[2]);
      string y_run_num = argv[2];
  
      UShort_t n_places;
      UShort_t ijk;
      UShort_t y_fail[3] = { 0, 0, 0};
      TString shift;
      TString name;
      TString ans;

      TStopwatch timer;
      timer.Start();

      n_places=6;
      int n_zeros;
      
      n_zeros = n_places - y_run_num.size();
      shift = "";
      for ( ijk = 0; ijk < n_zeros; ++ijk) {
	shift += 0;
      }
      
      TString y_file = path_to_data;
      y_file += "/Stage0_Histograms_Run_";
      y_file += y_run_num;
      y_file += "_500ns_CW_0ns_CBT_0ns_DEBT.root";
 
      TString HistogramFileName_88y(y_file);
      cout << HistogramFileName_88y.Data() << endl;

      TString dummy_name_for_root_file ("root_dir_fitted/calibration_");    // TString dummy_name_for_root_file ("calibration_"); tutu
      dummy_name_for_root_file += shift;
      dummy_name_for_root_file += y_run_num;

      dummy_name_for_root_file += ".root";
      TString HistogramFileName_out(dummy_name_for_root_file);

      cout<<"Output Histogram File: " << HistogramFileName_out.Data() << endl;

      TFile* f_88y= new TFile(HistogramFileName_88y.Data(),"READ");

      //Background from empty beam off runs
      TString y_bkgfile = path_to_data;
      y_bkgfile += "/Stage0_Histograms_Run_";
	  //y_bkgfile += "113420"; //2019
      y_bkgfile += "107965";    //2018                               
      y_bkgfile += "_500ns_CW_0ns_CBT_0ns_DEBT.root";
      
      TFile *f_bkg = new TFile(y_bkgfile.Data(),"READ");

      TFile* f_out= new TFile(HistogramFileName_out.Data(),"RECREATE");

      TCanvas *cOut[11];
      for (int cp=0; cp<11; cp++) {
	cOut[cp] = new TCanvas(Form("Board_%d",cp),Form("Board_%d",cp));
	cOut[cp]->Divide(4,4);
      }

      TCanvas *cFitResults = new TCanvas("FitResults","FitResults");
      cFitResults->Divide(18,9,0,0);

      int board_counter=0;
      int channel_counter=1;

      cout<<"Making template histograms"<<endl;
      TH2D* ADC_Raw;
      TH1D* histo_88y;    
      TH1D *hT0;
      
      TH2D *hADC_Raw_Bkg;
      TH1D *hT0_Bkg;
     
      //TString filename  ( HistogramFileName_88y.Data() );
      TString filename2 ( HistogramFileName_88y.Data() );
 
      filename2 += ( ".peak_positions" );
      FILE*	fp2 = fopen( filename2.Data(), "w" );
      fprintf(fp2," file %s \n",HistogramFileName_88y.Data());    
      fprintf(fp2,"DetID, Pos_0.898_MeV, Pos_1.836_MeV \n"); 

      filename2 = HistogramFileName_88y.Data() ;
      filename2+= ".peak1_position";
      FILE*	fp3 = fopen( filename2.Data(), "w" );

      filename2 = HistogramFileName_88y.Data() ;
      filename2+= ".peak2_position";
      FILE*	fp4 = fopen( filename2.Data(), "w" );

      fprintf(fp3," 898 keV \n");    
      fprintf(fp4," 1836 keV \n");    

      cout<<"Made output files"<<endl;

      TString grace_ver ("calib_values/calib_values");
      grace_ver += "_";
      grace_ver += y_run_num;
      grace_ver += ".out";

      TString dance_ver ("param_out/param_out_");
      dance_ver += y_run_num;
      dance_ver += ".txt";

      //FILE* grace_file = fopen(grace_ver, "w" );                          //commented out tutu
      ofstream dance_calib; 
      dance_calib.open(dance_ver);
  
      float params_in[11] = { 3.6e-04,    // MeV_per_Ch
                              2.0e-02,    // offset
                              6.0e+02,    // c
                              4.0e-02,    // sigma
                              0.0e+00,    // compton level 0
                              0.0e+00,    // compton level 1
                              1.0e+03,    // low energy a0
			      -6.0e-02,   // low energy a1
                              0.0e+00,    // high energy a0
                              0.0e+00,    // high energy a1
                              0.0e+00 };  // constant background
  
      Double_t params_in_88y[11];
      Double_t params_88y_2[11];
      Double_t params_final_88y[11];
      
      Double_t p_linear_1[2];             // Low energy 88Y linear
      Double_t p_linear_2[2];             // High energy 88Y linear
      Double_t p[19];

      TString dummy_histo = his_name;
      n_places = 3;
      ijk = n_places;
      shift = "";
      while (ijk > 1 )
	{
	  ijk--;
	  if(first_det < pow(10.,ijk))
	    shift += "0";
	} 
      dummy_histo += shift; 
      dummy_histo += first_det;

      cout<<"Histogram Name: "<<dummy_histo.Data()<<endl;
     
      //Get the FG + BG
      ADC_Raw = (TH2D*)f_88y->Get("ISlow_ID_gamma");//hGamma");  //Added CP
      ADC_Raw->RebinX(rebin_factor);
      hT0 = (TH1D*)f_88y->Get("TimeBetweenT0s");
      hT0->GetXaxis()->SetRangeUser(10e6,60e6);

      //Get the BG
      hADC_Raw_Bkg = (TH2D*)f_bkg->Get("ISlow_ID_gamma");//hGamma");
      hADC_Raw_Bkg->RebinX(rebin_factor);
      hADC_Raw_Bkg->SetName("hGamma_Bkg");
      
      hT0_Bkg = (TH1D*)f_bkg->Get("TimeBetweenT0s");
      hT0_Bkg->SetName("TimeBetweenT0s_Bkg");
      hT0_Bkg->GetXaxis()->SetRangeUser(10e6,60e6);

      //Determine the scaling factor for the background
      double Scale_Factor = hT0->Integral()/hT0_Bkg->Integral();
      cout<<"Scale Factor: "<<Scale_Factor<<endl;                     //scale factor is -nan tutu***********
      
      hADC_Raw_Bkg->Scale(Scale_Factor);

      //ADC_Raw->Add(hADC_Raw_Bkg,-1); //unkludge this later!!
      
      cout<<"Obtained: "<<dummy_histo.Data()<<endl;
      histo_88y = (TH1D*)ADC_Raw->ProjectionX("projection",1,ADC_Raw->GetNbinsY());  //Added CP
      
      cout<<"Projected "<<histo_88y<<endl;                            //couts the address tutu***************
      
      int max_ch_orig = histo_88y->GetNbinsX();

      float low_limit = histo_88y->GetBinLowEdge(1);
      float high_limit = histo_88y->GetBinLowEdge(max_ch_orig + 1);
      TH1D* histo_88y_22na = new TH1D("histo_88y_22na", "histo_88y_22na",
				      max_ch_orig , low_limit, high_limit);    
      TF1 *func_linear_1   = new TF1("fitf_linear_1", fitf_linear, ll[source], ul_linear[source],2);

      func_linear_1->SetLineColor(kCyan);

      TF1 *func_88y_1   = new TF1("fitf_88y_1", fitf_88y, ll[source], ul[source], 11);
      func_88y_1->SetLineColor(kBlack);
      func_88y_1->SetNpx(2 * max_ch_orig);

      TF1 *func_88y_2   = new TF1("fitf_88y_2", fitf_88y, ll[source], ul[source], 11);
      func_88y_2->SetLineColor(kBlue);
      func_88y_2->SetNpx(2 * max_ch_orig);

      TF1 *func_88y_3   = new TF1("fitf_88y_3", fitf_88y, ll[source], ul[source], 11);
      func_88y_3->SetLineColor(kRed);
      func_88y_3->SetNpx(2 * max_ch_orig);

      int i;
      for ( i = 0; i < first_det; i++)
	{
	  dance_calib << i << " 0. 0. 0. 0. 0." << endl;
	  //fprintf(grace_file, "%d   %g   %g   %g   %g   %g \n",                         //commented out tutu
	  //i,0.,0.,0.,0.,0.);
	}

      for( i = first_det; i < last_det+1; i++ ) {
	int j = i;
	n_places = 3;
	ijk = n_places;
	shift = "";
	while (ijk > 1 )
	  {
	    ijk--;
	    if(j < pow(10.,ijk))
	      shift += "0";
	  } 
	name = his_name;
	name += shift;
	name += j;
	TString HistogramName ( name );
	name += "Canvas";
	TString CanvasName ( name );
		
	
	cout<<"Obtained: "<<HistogramName.Data()<<endl;
	if(histo_88y) {
	  histo_88y->Delete();
	}
	histo_88y = (TH1D*)ADC_Raw->ProjectionX(Form("projection_%d",i),i+1,i+1);  //Added CP
				
	ijk=n_places;
	shift = "";
	while (ijk > 1 )
	  {
	    ijk--;
	    if(i < pow(10.,ijk))
	      shift += "0";
	  } 

	TString name2 ( "Gamma_Fit_" );
	name2 += shift;
	name2 += i;
	TString HistogramFitName ( name2 ); 
      
	TString energy_name_y ( "Y_Energy_Calib_" );
	energy_name_y += shift;
	energy_name_y += i;
	TString YHistogramEnergyName ( energy_name_y );

	TString y_namef ( "Y_Fit_Function_" );
	y_namef += shift;
	y_namef += i;
	TString YFitFuncName ( y_namef );

	int start = histo_88y->FindBin(ll[source]);
	int end = histo_88y->FindBin(ul[source]) + 1;

	for( int j = start; j < end; j++ ) 
	  {
	    double content = histo_88y->GetBinContent(j) ; 
	    histo_88y_22na->SetBinContent(j,content) ; 
	    histo_88y_22na->SetName(Form("Detector_%d",i));
	  }
	
	cout << endl << i << ":   fitting histogram " << endl;
  
	func_linear_1->SetParLimits(1,-5000.,0.);
	histo_88y_22na->Fit("fitf_linear_1","rq");
	histo_88y_22na->Fit("fitf_linear_1","rq");
	func_linear_1->GetParameters(p_linear_1);
 
	// Sets initial values and parameter names
      
	double MeV_per_Ch;
	double off_set;
	double c;
	double sigma;
	double comp[2];           // compton level 
	double lin[2][2];         // linear background slope 
	double const_back;        // constant background
	double x_ll;
	double x_ul;
	double x_0;

	Double_t integ = histo_88y_22na->Integral(histo_88y_22na->FindBin(ll[source]),histo_88y_22na->FindBin(ul[source]));
	Double_t integ_histo_88y = histo_88y_22na->Integral(histo_88y_22na->FindBin(ll[source]),histo_88y_22na->FindBin(ul[source]),"Width");

	for (int j=0; j<11; j++) 
	  {
	    params_in_88y[j] = params_in[j] ;
	  }	

	params_in_88y[4] = 3.* params_in_88y[2];
	params_in_88y[5] = 1.* params_in_88y[2];

	MeV_per_Ch    = params_in_88y[0];
	off_set       = params_in_88y[1];
	c             = params_in_88y[2];
	sigma         = params_in_88y[3];
	comp[0]       = params_in_88y[4];
	comp[1]       = params_in_88y[5];
	lin[0][0]     = params_in_88y[6];
	lin[0][1]     = params_in_88y[7];
	lin[1][0]     = params_in_88y[8];
	lin[1][1]     = params_in_88y[9];
	const_back    = params_in_88y[10];

	x_ll = MeV_per_Ch * ll[source] + off_set;
	x_ul = MeV_per_Ch * ul[source] + off_set;
    
	if ( lin[0][1] == 0.) lin[0][1] = 1.;
	
	x_0  = -lin[0][0]/lin[0][1]  ;
   
	float integral_88y   = 0.5*(x_0-x_ll)*(lin[0][1]*x_0+lin[0][0]);
	integral_88y  += comp[0] * (ec[source][0]-x_ll);
	integral_88y  += comp[1] * (ec[source][1]-x_ll);
	integral_88y  += const_back * (x_ul-x_ll);
	integral_88y  += 0.5 * (x_ul-x_ll) * (lin[1][1] * x_ll + lin[1][0]);
	integral_88y  += c  * 2.;
	integral_88y  /= MeV_per_Ch;

	float new_c_88y = c;
	if (integral_88y > 0. && c>0. && integ >0.) 
	  {
	    new_c_88y    = c/integral_88y*integ_histo_88y;
	    params_in_88y[4]  *= new_c_88y / params_in_88y[2];   
	    params_in_88y[5]  *= new_c_88y / params_in_88y[2];   
	    params_in_88y[6]  *= new_c_88y / params_in_88y[2];   
	    params_in_88y[8]  *= new_c_88y / params_in_88y[2];   
	    params_in_88y[10]  *= new_c_88y / params_in_88y[2];   
	    params_in_88y[2]   = new_c_88y  ;
	  }
 
	Double_t ch1 = (eg[source][0] - params_in_88y[1])/params_in_88y[0];
	Double_t ch2 = (eg[source][1] - params_in_88y[1])/params_in_88y[0];
	Double_t avg = 0.;
	  
	Double_t threshold = integ_histo_88y * 0.4 / (ul[source]-ll[source]);
	cout << "       Threshold = " << threshold << " => ";
	threshold *= nbr_sum_ch;
	
	start = histo_88y_22na->FindBin(ll[source]);
	end   = histo_88y_22na->FindBin(ul[source]);
   
	for( int j = end; j > end - nbr_sum_ch; j-- ) 
	  {
	    avg += histo_88y_22na->GetBinContent(j);
	  }
	int channel = end - nbr_sum_ch_div_2;

	do 
	  {
	    avg += histo_88y_22na->GetBinContent(channel 
						 - nbr_sum_ch_div_2 - 1) 
	      - histo_88y_22na->GetBinContent(channel 
					      + nbr_sum_ch_div_2);
	    channel -= 1;
	  }
	while (avg < threshold  && channel > start) ;  
   
	Double_t avg_old = avg - 10.;

	do 
	  {
	    avg_old = avg;
	    avg += histo_88y_22na->GetBinContent(channel 
						 - nbr_sum_ch_div_2 - 1) 
	      -histo_88y_22na->GetBinContent(channel + nbr_sum_ch_div_2);
	    channel -= 1;
	  }
	while (avg_old < avg  && channel > start) ;
   
	if (channel == start)  // search was not successful, try orig value
	  { 
	    channel = histo_88y_22na->FindBin(ch2);
	    cout << "      Search failed--using centroid from input file" 
		 << endl;
	  }

	params_in_88y[0] *=  ch2 / histo_88y_22na->GetBinCenter(channel); 

	cout << "MeV/chan = " << params_in_88y[0] << endl;

	params_in_88y[6] = - p_linear_1[1] /  params_in_88y[0] * off_set 
	  + p_linear_1[0]-params_in_88y[4] 
	  - params_in_88y[5]; 
	params_in_88y[7] = p_linear_1[1] / params_in_88y[0];

       	TF1 *func_linear_2 = new TF1("fitf_linear_2", fitf_linear,ll_linear2[source],ul[source],2);
       	//TF1 *func_linear_2 = new TF1("fitf_linear_2", fitf_linear, 1000, 1300,2);

	//cout<<"Linear 2: "<< histo_88y_22na->GetBinLowEdge(channel) + he_offset<<"  "<<
	//  histo_88y_22na->GetBinLowEdge(channel) + he_offset + he_width<<endl;

	p_linear_2[0] = lin[1][0];
	p_linear_2[1] = lin[1][1];
	func_linear_2->SetParameters(p_linear_2);
	histo_88y_22na->Fit("fitf_linear_2","rmlqn");
	histo_88y_22na->Fit("fitf_linear_2","rmlqn");
	func_linear_2->GetParameters(p_linear_2);
	
	params_in_88y[8] = - p_linear_2[1] /  params_in_88y[0] * off_set
	  + p_linear_2[0]; 
	params_in_88y[9] = p_linear_2[1] / params_in_88y[0];

	//   params_in_88y[4] *=  ch2 / histo_88y_22na->GetBinCenter(channel); 
	func_88y_1->SetParameters(params_in_88y);                                      
	//  func_88y_1->FixParameter(0, params_in_88y[0]);  
	func_88y_1->FixParameter(1, params_in_88y[1]);  
	//  func_88y_1->FixParameter(2, params_in_88y[2]);  
	//  func_88y_1->FixParameter(3, params_in_88y[3]);  
	func_88y_1->FixParameter(4, params_in_88y[4]);  
	func_88y_1->FixParameter(5, params_in_88y[5]);  
	func_88y_1->FixParameter(6, params_in_88y[6]);  
	func_88y_1->FixParameter(7, params_in_88y[7]);  
	func_88y_1->FixParameter(8, params_in_88y[8]);  
	func_88y_1->FixParameter(9, params_in_88y[9]);  
	func_88y_1->FixParameter(10, params_in_88y[10]);  
	
	func_88y_1->SetParLimits(0,params_in[0]*0.7 , params_in[0]*1.3);
	//  func_88y_1->SetParLimits(1, -0.10,0.25); 
	func_88y_1->SetParLimits(3, 0.060, 0.2);//0.030, 0.080);
	//  func_88y_1->SetParLimits(4, 0.0, 5. * params_in_88y[2]);
	//  func_88y_1->SetParLimits(5, 0.0, 5. * params_in_88y[2]);

	// Fit histogram in range defined by function
	int fit_return;

	fit_return = histo_88y_22na->Fit("fitf_88y_1","rmlqn"); 
	fit_return = histo_88y_22na->Fit("fitf_88y_1","rmlqn");
	fit_return = histo_88y_22na->Fit("fitf_88y_1","rmlqn");

	func_88y_1->GetParameters(params_88y_2);
	func_88y_2->SetParameters(params_88y_2);

	func_88y_2->FixParameter(0, params_88y_2[0]);  
	func_88y_2->FixParameter(1, params_88y_2[1]);  
	//  func_88y_2->FixParameter(2, params_88y_2[2]);  
	func_88y_2->FixParameter(3, params_88y_2[3]);  
	//  func_88y_2->FixParameter(4, params_88y_2[4]);  
	//  func_88y_2->FixParameter(5, params_88y_2[5]);  
	func_88y_2->FixParameter(6, params_88y_2[6]);  
	func_88y_2->FixParameter(7, params_88y_2[7]);  
	func_88y_2->FixParameter(8,params_88y_2[8]);  
	func_88y_2->FixParameter(9, params_88y_2[9]);  
	func_88y_2->FixParameter(10, params_88y_2[10]);  
   
	//  func_88y_2->SetParLimits(0, 0.0003, 0.0012);
	//  func_88y_2->SetParLimits(1, -0.10,0.25);
	func_88y_2->SetParLimits(4, 0.0, 5. * params_in_88y[2]);
	func_88y_2->SetParLimits(5, 0.0, 5. * params_in_88y[2]);


	// Fit histogram in range defined by function

	fit_return = histo_88y_22na->Fit("fitf_88y_2","rmlq"); 
	fit_return = histo_88y_22na->Fit("fitf_88y_2","rmlq");
	fit_return = histo_88y_22na->Fit("fitf_88y_2","rmlq");

	func_88y_2->GetParameters(params_final_88y);
	func_88y_3->SetParameters(params_final_88y);
   
	// Fit histogram in range defined by function
	  
	//  func_88y_3->FixParameter(0,params_final_88y[0]);  
	//  func_88y_3->FixParameter(1,params_final_88y[1]);  
	//  func_88y_3->FixParameter(2,params_final_88y[2]);  
	//  func_88y_3->FixParameter(3,params_final_88y[3]);  
	//  func_88y_3->FixParameter(4,params_final_88y[4]);  
	//  func_88y_3->FixParameter(5,params_final_88y[5]);  
	//  func_88y_3->FixParameter(6,params_final_88y[6]);  
	//  func_88y_3->FixParameter(7,params_final_88y[7]);  
	//  func_88y_3->FixParameter(8,params_final_88y[8]);  
	//  func_88y_3->FixParameter(9,params_final_88y[9]);  
	//  func_88y_3->FixParameter(10,params_final_88y[10]);  
	  
	//undofunc_88y_3->SetParLimits(0,0.0002, 0.00035);
       	//undofunc_88y_3->SetParLimits(1, -50,50);
	//func_88y_3->SetParLimits(3, 0.010, 0.120);

	//undofunc_88y_3->SetParLimits(4, 0.0, 5. * params_in_88y[2]);
	//undofunc_88y_3->SetParLimits(5, 0.0, 5. * params_in_88y[2]);


	fit_return = histo_88y_22na->Fit("fitf_88y_3","rmlqn");  
	fit_return = histo_88y_22na->Fit("fitf_88y_3","rmlqn");
	fit_return = histo_88y_22na->Fit("fitf_88y_3","rmlqn");

	func_88y_3->GetParameters(params_final_88y);

	ch1 = (eg[source][0] - params_final_88y[1])/params_final_88y[0];
	ch2 = (eg[source][1] - params_final_88y[1])/params_final_88y[0];              
	
	//
	//  Now fit both together
	//
	p[0]  = params_final_88y[0];    // MeV_per_Ch
	p[1]  = params_final_88y[1];    // MeV_offset
	p[2]  = params_final_88y[2];    // Integral 88Y
	p[4]  = params_final_88y[3];    // sigma (resolution)
	p[5]  = params_final_88y[4];    // comp[0] 88Y
	p[6]  = params_final_88y[5];    // comp[1] 88Y
	p[7]  = params_final_88y[6];    // lin[0][0] 88Y
	p[8]  = params_final_88y[7];    // lin[0][1] 88Y
	p[9]  = params_final_88y[8];    // lin[1][0] 88Y
	p[10] = params_final_88y[9];    // lin[1][1] 88Y
	p[11] = params_final_88y[10];   // const_back 88Y

	if(int_run_num >= 100639) {
	  dance_calib << i << " " << p[1]*1000 << " " << p[0]*1000. << " " << 0. << " " << 0. << " " << p[0]*6000.0 << endl;
	  //dance_calib << i  << "\t" << p[0]*1000. << endl;
	}
	else {
	  dance_calib << i << " " << p[1]*1000 << " " << p[0]*1000. << " " << 0. << " " << 0. << " " << p[0]*3500.0 << endl;
	}


	//fprintf(grace_file, "%d  %g  %g  %g  %g  %g \n",i,p[0],p[1],                      //commented out tutu
	//	p[2],p[3],p[4]);
  
	histo_88y_22na->SetAxisRange(0.,ul[source],"x");
  
	histo_88y_22na->DrawCopy("HIST");                      

	//  histo_88y_22na->SetBinError(1,100.);

	
	//   func_88y_1->GetParameters(params_final_88y);
	//   func_linear_1->DrawCopy("same");
	//   func_linear_2->DrawCopy("same");
	//func_88y_1 ->DrawCopy("same");
	// func_88y_2->DrawCopy("same");
       	func_88y_3->DrawCopy("same");                    
	//func_88y_1->DrawCopy();
	//	fFit_CP[i]->DrawCopy("same");

	TH1D* energy_histo_y = new TH1D("energy_histo_y", 
					"Y Energy Histogram", max_ch_orig, p[1], high_limit*p[0]+p[1]); 

	int y_start = histo_88y->FindBin(ll[source]);
	int y_end = histo_88y->FindBin(ul[source]) + 1;

	energy_histo_y->SetAxisRange(0.,
				     energy_histo_y->GetBinLowEdge(y_end+1),"x");

	for( int j = y_start; j < y_end; j++ ) 
	  {
	    double content = histo_88y->GetBinContent(j) ; 
	    energy_histo_y->SetBinContent(j,content) ; 
	  }

	f_out->cd();
	  
	cOut[board_counter]->cd(channel_counter);
	histo_88y_22na->DrawCopy("HIST");
	       	func_88y_3->DrawCopy("same");

	cout<<"Draw i= "<<i<<"  board: "<<board_counter<<"  channel: "<<channel_counter<<endl;
	  
	if(channel_counter==16) {
	  channel_counter=1;
	  board_counter++;
	}
	else {
	  channel_counter++;
	}

	histo_88y_22na->Write(HistogramFitName);
	energy_histo_y->Write(YHistogramEnergyName);
	func_88y_3->Write(YFitFuncName);

	cFitResults->cd(i+1);
	histo_88y_22na->DrawCopy("HIST");
       	func_88y_3->DrawCopy("same");


	if (energy_histo_y) energy_histo_y->Delete();

      } 
      for ( i = last_det+1; i < 174; i++)
	{
	  dance_calib << i << " 0. 0. 0. 0. 0." << endl;
	}
      
      dance_calib.close();
      //fclose(grace_file);                                              //commented out tutu                                
      
      f_out->cd();
      for(int cp=0; cp<11; cp++) {
	cOut[cp]->Write();
      }

      cFitResults->Write();

      cout<<"*********************************"<<endl;
      cout<<"ROOT - Time at the end of job:"<<endl;
      cout<<"CpuTime = "<<timer.CpuTime()<<" seconds"<<endl;
      cout<<"RealTime = "<<timer.RealTime()<<" seconds"<<endl;
      cout<<"*********************************"<<endl;

      cout << endl;
      cout << "Fit failures: " << y_fail[0] << "  " << y_fail[1] << "  "
	   << y_fail[2] << endl;
      cout<<"Supposed failures: ";
      for(int cp=0; cp<(int)y_fails.size(); cp++) {
	cout<<" "<<y_fails[cp];
      }
      cout<<endl;
      timer.Stop();
    }
  
  return 0;
}
/*---------------------------------------------------------------------------
  ---------------------------------------------------------------------------*/

Double_t fitf_88y(Double_t *x, Double_t *par)
{
  Double_t c,sigma,MeV_per_Ch,off_set;
  Double_t s0, s1, sc0, sc1;
  Double_t f0, f1;
  Double_t bg;
  Double_t e;
  Double_t comp[2];
  Double_t lin[2][2];
  Double_t const_back;
  Double_t fitval,s_norm;
  MeV_per_Ch	= par[0];
  off_set	= par[1];
  c		= par[2];
  sigma	        = par[3];
  comp[0]       = par[4];
  comp[1]       = par[5];
  lin[0][0]     = par[6];
  lin[0][1]     = par[7];
  lin[1][0]     = par[8];
  lin[1][1]     = par[9];
  const_back    = par[10];
   
  //current energy
  e = x[0]*MeV_per_Ch + off_set;
  
  s_norm = 1. / sigma;      // 1/resolution at 1 MeV

  //Normalize Photopeak Resoultion at eg to what it was at 1 MeV
  s0  = s_norm / sqrt(eg[source][0]);   // = 1/sqrt(e0) /sigma   
  s1  = s_norm / sqrt(eg[source][1]);   // = 1/sqrt(e1) /sigma
  
  //Normalize Compton edge resoultion at ec to what it was at 1 MeV
  sc0 = s_norm / 2.0*sqrt(ec[source][0]);  // = 1/sqrt(e0) /sigma
  sc1 = s_norm / 2.0*sqrt(ec[source][1]);  // = 1/sqrt(e1) /sigma

  //Area = efficiency  *  branch ratio *  1/sig  *exp[ -(x-b)^2 * (1/c)^2 / 2]   (Gaussian) 
  f0 =  eff[source][0] * br[source][0] * s0 * TMath::Exp(-(e-eg[source][0]) * (e-eg[source][0]) * s0 * s0 / 2.);
  f1 =  eff[source][1] * br[source][1] * s1 * TMath::Exp(-(e-eg[source][1]) * (e-eg[source][1]) * s1 * s1 / 2.);
   
  //background terms
  bg  = max( e * lin[0][1] + lin[0][0],0.);
  bg += max( e * lin[1][1] + lin[1][0],0.);
  bg += const_back ;
  if (source !=3) //PuBe you're fitting 4.04+1st escape-only one gamma ray!
    bg += comp[0]*TMath::Erfc(sc0*(e-ec[source][0]))/2.;
  bg += comp[1]*TMath::Erfc(sc1*(e-ec[source][1]))/2.;
  
  //area under the peaks 1/sqrt(2Pi)*sigma*
  fitval = (1./root_two_pi) * c * (f0+f1) + bg ;//+ background;
  
  return fitval;
}

/*---------------------------------------------------------------------------
  ---------------------------------------------------------------------------*/


Double_t fitf_linear(Double_t *x, Double_t *par)
{
  Double_t lin[2];
  Double_t fitval;
  
  lin[0] = par[0];
  lin[1] = par[1];
   
  fitval = lin[1]*x[0] + lin[0] ;//+ background;

  return fitval;
}


Double_t compton(Double_t E)
{
  Double_t e_comp;
  Double_t me = 0.511;
  
  e_comp = 2. * E * E;
  e_comp /= (me + 2 * E) ;

  return e_comp;
} 
