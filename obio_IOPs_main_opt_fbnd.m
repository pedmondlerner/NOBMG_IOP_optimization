%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Driver script for obio_rad_off
% produces offline fields for PAR, as 
% well as chlorophyll fields used in offline computation
% Paul Lerner
% 06/01/2022
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [f,freal,PARmat_est,PARmat_real_est] = obio_IOPs_main_opt_fbnd(x)

global obioS flag_static

wkdir = pwd; % start in directory you want IOP profiles and plots saved in
seasons = obioS.seasons;
basin_nms = obioS.basin_nms;
path_chl = strcat(wkdir,'/BGC_ARGO_data/CHLA_08012018.txt');
path_par = strcat(wkdir,'/BGC_ARGO_data/PAR_08012018.txt');
use_acdom_MODIS = obioS.use_acdom_modis;
profnums ={'-1.8';'-1.6';'-1.4';'-1.2';'-1';'-0.8';'-0.6';'-0.4';'-0.2';'0';'0.2';'0.4';'0.6';'0.8';'1';'1.2';'1.4';'1.6';'1.8';'2'}; % these take the average IOP profile from compilation
profnums = {'2'};
prof_dir = strcat(wkdir,'/IOP_profiles/'); % directory of IOP profiles
model_output = 'selected_modelE_arrays_v2_2';
path_irr_seas = strcat(wkdir,'/',model_output,'/'); % path where seasonal irradiance arrays exist
path_irr_avg = strcat(wkdir,'/',model_output,'/annual_ACC_files/');
path_chl_avg = strcat(wkdir,'/',model_output,'/annual_ACC_files/');
path_chl_seas = strcat(wkdir,'/',model_output,'/seasonal_ACC_files/');
path_eda = strcat(wkdir,'/spectral_coefficients/','eda_esa_ratios.asc');
path_abw = strcat(wkdir,'/spectral_coefficients/','abw25b.dat');
strcat(wkdir,'/files_forIOPopt');
pathacdom = strcat(wkdir,'/files_forIOPopt');
path_ndet = strcat(wkdir,'/',model_output,'/N_det/');
acdom_seas = {'20021221_20220320.L3m.SCWI';'20030321_20220620.L3m.SCSP';'20020621_20220920.L3m.SCSU';'20020921_20221220.L3m.SCAU'};
runID = 'E21obio12_wPARfx'; % runID for yearly averaged model output
yravg=  '2162-2171'; % averaging period for yearly averaged model output
svnmIOPs = 'IOP_v2_';
f = 0; % output is PAR in Ein/m2/d
freal = 0;
lam = obioS.lam;
IOPsfull = obioS.IOPsfull;
IOPsfull_std = obioS.IOPsfull_std;
% first, create the IOP data file from x

if ~exist(prof_dir, 'dir') 
  mkdir strcat(wkdir,'/','IOP_profiles')
end


cd(strcat(wkdir,'/','IOP_profiles'));


aphy_diat = zeros(length(lam),1);
aphy_chlo = zeros(length(lam),1);
aphy_cyan = zeros(length(lam),1);
aphy_cocc = zeros(length(lam),1);
bphy_diat = zeros(length(lam),1);
bphy_chlo = zeros(length(lam),1);
bphy_cyan = zeros(length(lam),1);
bphy_cocc = zeros(length(lam),1);

cnt = 0;
for i = 1:length(lam);
   if flag_static(1) == 1;
     aphy_diat(i) = IOPsfull(i)*exp(x(1));
   else;
     aphy_diat(i) = IOPsfull(i);
   end

   if flag_static(2) == 1;
     aphy_chlo(i) = IOPsfull(i+length(lam))*exp(x(2));
   else;
     aphy_chlo(i) = IOPsfull(i+length(lam));
   end

   if flag_static(3) == 1;
     aphy_cyan(i) = IOPsfull(i+2*length(lam))*exp(x(3));
   else
     aphy_cyan(i) = IOPsfull(i+2*length(lam));
   end

   if flag_static(4) == 1;
     aphy_cocc(i) = IOPsfull(i+3*length(lam))*exp(x(4));
   else
     aphy_cocc(i) = IOPsfull(i+3*length(lam));
   end

   if flag_static(5) == 1;
     bphy_diat(i) = IOPsfull(i+4*length(lam))*exp(x(5));
   else;
     bphy_diat(i) = IOPsfull(i+4*length(lam));
   end

   if flag_static(6) == 1;
     bphy_chlo(i) = IOPsfull(i+5*length(lam))*exp(x(6));
   else;
     bphy_chlo(i) = IOPsfull(i+5*length(lam));
   end

   if flag_static(7) == 1;
     bphy_cyan(i) = IOPsfull(i+6*length(lam))*exp(x(7));
   else;
     bphy_cyan(i) = IOPsfull(i+6*length(lam));
   end

   if flag_static(8) == 1;
     bphy_cocc(i) = IOPsfull(i+7*length(lam))*exp(x(8));
   else;
     bphy_cocc(i) = IOPsfull(i+7*length(lam));
   end



end



 aphy_dino = aphy_cocc;
 bphy_dino = bphy_cocc;


 ABmat = [aphy_diat,bphy_diat;aphy_chlo,bphy_chlo;aphy_cyan,bphy_cyan;aphy_cocc,bphy_cocc]; % abosrption/backscatter matrix

%  fid = fopen('IOP_tempopt.dat', 'wt');
 %%Phytoplankton group chlorophyll-specific
 %%absorption and total scattering coefficients.
 %%Diatoms, Chlorophytes, Cyanobacteria
 %%Coccolithphores, and Dinoflagellates, grouped as
 %%ac, bc within each heading
 %%Format: i4,2f10.4
 %%Diatoms 
        
%%  fprintf(fid,'%s\n','Phytoplankton group chlorophyll-specific');
%%  fprintf(fid,'%s\n','absorption and total scattering coefficients.');
%%  fprintf(fid,'%s\n','Diatoms, Chlorophytes, Cyanobacteria');
%%  fprintf(fid,'%s\n','Coccolithphores, and Dinoflagellates, grouped as');
%%  fprintf(fid,'%s\n','ac, bc within each heading');
%%  fprintf(fid,'%s\n','Format: i4,2f10.4');
%%  fprintf(fid,'%s\n','Diatoms');
%%  fprintf(fid, '%4g   %7.4f   %7.4f\n',[repmat(lam,[1,1]),aphy_diat,bphy_diat]');
%%  fprintf(fid,'%s\n','Chlorophytes');
%%  fprintf(fid, '%4g   %7.4f   %7.4f\n',[repmat(lam,[1,1]),aphy_chlo,bphy_chlo]');
%%  fprintf(fid,'%s\n','Cyanobacteria');
%%  fprintf(fid, '%4g   %7.4f   %7.4f\n',[repmat(lam,[1,1]),aphy_cyan,bphy_cyan]');
%%  fprintf(fid,'%s\n','Coccolithophores');
%%  fprintf(fid, '%4g   %7.4f   %7.4f\n',[repmat(lam,[1,1]),aphy_cocc,bphy_cocc]');
%%  fprintf(fid,'%s\n','Dinoflagellates');
%%  fprintf(fid, '%4g   %7.4f   %7.4f\n',[repmat(lam,[1,1]),aphy_dino,bphy_dino]');
          
        
%  fclose(fid);


cd(wkdir);



  if ~exist(strcat(wkdir,'/','IOP_profiles_chlnorm'), 'dir')
    pwd
    mkdir(strcat(wkdir,'/','IOP_profiles_chlnorm'))
  end

  if ~exist('obio_rad_figs','dir');
    mkdir   'obio_rad_figs'
  end 


% need lat/lons as arguments for obio_rad_off, even if they are not used

  latmin = -90;
  latmax = 90;
  lonmin = -180;
  lonmax = 180;
  obioS.useacdomMODIS = use_acdom_MODIS;
% IOPs by specis
  obioS.pathchl = path_chl;
%  obioS.path_IOPs_species = strcat(wkdir,'/IOP_profiles/','IOP_tempopt.dat'); % tempeorary IOP profile from optimziaiton driver
  obioS.path_eda = path_eda;
  obioS.path_abw = path_abw; 
  obioS.runID = runID;
  obioS.yravg = yravg;
%  obioS.acdom = strcat(pathacdom,'/AQUA_MODIS.20020621_20220920.L3m.SCSU.IOP.adg_443.4km.nc');
%  obioS.path_ndet = strcat(path_ndet,'/DJF2142-2151.N_detE21obio12_wPARfx.nc');

 
% first, we need to either convert the species-specific to chl-normalized IOPs, if this does not already exist
%  save_IOPs = 1;
%  use_pfun = 1;
%  season = 'DJF';
%  basin_nm = 'NASTG';
%  acbc_ntr = 0;
%  chg_sct = 1;
%  obioS.savenameIOPs = strcat(svnmIOPs,'IOP_tempopt.mat');

% use annual mean files for solar radiation, just to get chl-normalized IOPs
%  path_irr.Es = strcat(path_irr_avg, ...
%                            'ANN',yravg,'.obio_ij',runID,'.nc');
%  path_irr.Ed = strcat(path_irr_avg, ...
%                            'ANN',yravg,'.obio_ij',runID,'.nc');
%  path_irr.solz = strcat(path_irr_avg, ...
%                            'ANN',yravg,'.obio_ij',runID,'.nc');

%  chl_dir = strcat(path_chl_avg, ...
%                          'ANN',yravg,'.obio_ijl',runID,'.nc');
%  path_IOPs = obioS.path_IOPs_species;


%  [chl,PAR,depth,actotall,acdomprof,atot,actotlam,acdom,lam] = obio_rad_off(latmin,latmax,lonmin,lonmax,chl_dir,path_irr,path_IOPs,basin_nm,season,use_pfun,acbc_ntr,save_IOPs,chg_sct);

  obioS.path_IOPs_species = strcat(wkdir,'/IOP_profiles/','IOP_tempopt.dat'); % tempeorary IOP profile from optimziaiton driver
  obioS.pathchl = path_chl;
  obioS.savename = strcat('obs_',svnmIOPs,'IOP_tempopt.mat');
  obioS.savepltsdir = strcat('obio_rad_figs');
  chg_sct = 1;
  acbc_ntr = 0;
  use_pfun =1;
  save_IOPs = 0;
  path_IOPs = ABmat;
  for b =1:length(basin_nms); 
    for s = 1:length(seasons);
% create path for PAR data for comparions

%    obioS.pathchl = strcat('/discover/nobackup/projects/giss_ana/users/plerner/selected_modelE_arrays/oijl_chln/', ...
%                           char(seasons(s)),yravg,'.oijl_chln',runID,'.nc');
%    path_par = strcat('/discover/nobackup/projects/giss_ana/users/plerner/selected_modelE_arrays/parn_em2d/', ...
%                           char(seasons(s)),yravg,'.parn_em2d',runID,'.nc');
      chl_dir = path_chl;

      path_irr.Es = strcat(path_irr_seas,'oij_Esrefn/', ...
                           char(seasons(s)),yravg,'.oij_Esrefn',runID,'.nc');
      path_irr.Ed = strcat(path_irr_seas,'oij_Edrefn/', ...
                           char(seasons(s)),yravg,'.oij_Edrefn',runID,'.nc');
      path_irr.solz = strcat(path_irr_seas,'oij_solzn/', ...
                           char(seasons(s)),yravg,'.oij_solzn',runID,'.nc');
      chl_dir = [path_chl_seas,char(seasons(s)),yravg,'.obio_ijl',runID,'.nc'];

      obioS.acdom = strcat(pathacdom,'/AQUA_MODIS.',char(acdom_seas(s)),'.IOP.adg_443.4km.nc');

      obioS.path_ndet = strcat(path_ndet,'/',char(seasons(s)),yravg,'.N_det',runID,'.nc');

%%% assign correct global variables %%%

      obioS.Ed = obioS.Edmat(b,s);
      obioS.Es = obioS.Esmat(b,s);
      obioS.cosz = obioS.coszmat(b,s) ;
      obioS.tot_chl = squeeze(obioS.chlmat(:,b,s));
      obioS.obio_P = squeeze(obioS.obio_Pmat(b,s,:,:));
      obioS.acdom450 = squeeze(obioS.acdom450mat(b,s,:));
      PARobs = squeeze(obioS.PARmat(:,b,s));
% run driver script
      basin_nm = char(basin_nms(b));
      %latmin = latmins(b);
      %latmax = latmaxes(b);
      %lonmin = lonmins(b);
      %lonmax = lonmaxes(b);


      season = char(seasons(s));

      [chl,PAR,depth,actotall,acdomprof,atot,actotlam] = obio_rad_off_opt(obioS,chl_dir,path_irr,path_IOPs,basin_nm,season,use_pfun,acbc_ntr,save_IOPs,chg_sct);
      %eval(['CHLseason.',season,' = chl;']);
      %eval(['PARseason.',season,' = PAR;']);
      %eval(['DEPTHseason.',season,' = depth;']);
      %eval(['acdomseason.',season,' = acdomprof;']);
    PARmat_est(:,b,s) = PAR.*PARobs(1)/PAR(1);
    PARmat_real_est(:,b,s) = PAR;
    PAR = PAR(find(depth<200));
    f = vertcat(f,PAR.*PARobs(1)/PAR(1));
    freal = vertcat(freal,PAR);
    end % end over seasons
   
% plot PAR profiles from offline radiative transfer scheme and from observations

  end  % end over basin



f = f(2:end);
freal = freal(2:end);
f = f(~isnan(obioS.PARtotNAN));
freal = freal(~isnan(obioS.PARtotNAN));
end % function
