%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% IOP optimization driver
% uses mean and standard deviation of 
% IOP profiles compiled by Shabab Chowdhery for priors
% uses fmincon for optiomzation, using interior-poirnt algorithm
% currently finite differences need to be used to construct 
% objective function gradients

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


clear all
close all
clc

global obioS p Y genparam flag_static Proc


seasons = {'DJF';'MAM';'JJA';'SON'}; 
basin_nms = {'NASTG','SASTG','SPSTG','EQNASTZ','LAS','IRM','ICB','ATL','ATOI','IND'}
obioS.basin_nms = basin_nms;
obioS.seasons = seasons;
wkdir = pwd;
obioS.use_acdom_modis = 0;

% metadata for simulation

yravg=  '2162-2171' % averaging period for yearly averaged model output
runID = 'E21obio12_wPARfx' % runID for yearly averaged model output

wkdir = pwd; % directroy where model, BGC, and MODIS input files are stored
% paths to radiation files
model_output = 'selected_modelE_arrays_v2_2'
path_irr_seas = strcat(wkdir,'/',model_output,'/'); % path where seasonal irradiance arrays exist

% path to model chl fields
path_chl_seas = strcat(wkdir,'/',model_output,'/seasonal_ACC_files/');
% path to obs chl from BGC-ARGo

path_chl_obs = strcat(wkdir,'/','BGC_ARGO_data/CHLA_08012018.txt');

% path to MODIS cdom
pathacdom = strcat(wkdir,'/files_forIOPopt')

acdom_seas = {'20021221_20220320.L3m.SCWI';'20030321_20220620.L3m.SCSP';'20020621_20220920.L3m.SCSU';'20020921_20221220.L3m.SCAU'};

% load ocean depth

depth = ncread(strcat(wkdir,'/',model_output,'/seasonal_ACC_files/SON',yravg,'.obio_ijl',runID,'.nc'),'zoc');
% load IOP profiles

prof_dir_mean = strcat(wkdir,'/IOP_profiles/IOP_0xsd.dat');
prof_dir_med = strcat(wkdir,'/IOP_profiles/IOP_median.dat');
prof_dir_wstd = strcat(wkdir,'/IOP_profiles/IOP_1xsd.dat');
prof_dir_old = strcat(wkdir,'/IOP_profiles/IOP_oldxsd.dat');



path_abw = strcat(wkdir,'/spectral_coefficients/abw25b.dat');
path_eda = strcat(wkdir,'/spectral_coefficients/eda_esa_ratios.asc');
path_fedes = path_eda;
file_fIRR = load(path_fedes);
fEd = file_fIRR(:,2); % direct radiation fraction
fEs = file_fIRR(:,3); % diffuse radiation fraction
lam = file_fIRR(:,1); % wavelengths (nm)
WtoQ = zeros(length(lam));
fEd = fEd(find(lam<=775)); % > 775 nm not used in obio_rad subroutine.
fEs = fEs(find(lam<=775)); % > 775 nm not used in obio_rad subroutine.
lam = lam(find(lam<=775)); % > 775 nm not used in obio_rad subroutine.

obioS.lam = lam;
obioS.fEd = fEd;
obioS.fEs = fEs;
%% read in chl-specific IOPs from offline file

path_acbc_mean = prof_dir_mean;
path_acbc_med = prof_dir_med;
path_acbc_old = prof_dir_old;

path_acbc_wstd = prof_dir_wstd;



aw = zeros(length(lam),1);
bw = zeros(length(lam),1);

bbw = 0.5;

fid = fopen(path_acbc_mean);
tline_mean = fgetl(fid);



tlines_mean = cell(0,1);

while ischar(tline_mean);
  tlines_mean{end+1,1} = tline_mean;
  tline_mean = fgetl(fid);
end

fclose(fid);

fid = fopen(path_acbc_med);
tline_med = fgetl(fid);



tlines_med = cell(0,1);

while ischar(tline_med);
  tlines_med{end+1,1} = tline_med;
  tline_med = fgetl(fid);
end

fclose(fid);



fid = fopen(path_acbc_wstd);
tline_wstd = fgetl(fid);

tlines_wstd = cell(0,1);
  
while ischar(tline_wstd);
  tlines_wstd{end+1,1} = tline_wstd;
  tline_wstd = fgetl(fid);
end
  
fclose(fid);






fid = fopen(path_abw);
tline_w = fgetl(fid);

tlines_w = cell(0,1);

while ischar(tline_w);
  tlines_w{end+1,1} = tline_w;
  tline_w = fgetl(fid);
end

fclose(fid);


% assign chl-specific IOPs

for i=1:length(lam);

% diatoms
  tmp_mean = char(tlines_mean(i+7));
  ac_mean(1,i) = str2num(tmp_mean(9:14));
  bc_mean(1,i) = str2num(tmp_mean(19:24));

  tmp_med = char(tlines_med(i+7));
  ac_med(1,i) = str2num(tmp_med(9:14));
  bc_med(1,i) = str2num(tmp_med(19:24));


  tmp_wstd = char(tlines_wstd(i+7));
  ac_wstd(1,i) = str2num(tmp_wstd(9:14));
  bc_wstd(1,i) = str2num(tmp_wstd(19:24));


  tmpw = char(tlines_w(i+6));
  aw(i) = str2num(tmpw(15:20));
  bw(i) = str2num(tmpw(25:30));
% chlorophytes
  tmp_mean = char(tlines_mean(i+7+length(lam)+1));
  ac_mean(2,i) = str2num(tmp_mean(9:14));
  bc_mean(2,i) = str2num(tmp_mean(19:24));

  tmp_med = char(tlines_med(i+7+length(lam)+1));
  ac_med(2,i) = str2num(tmp_med(9:14));
  bc_med(2,i) = str2num(tmp_med(19:24));

  tmp_wstd = char(tlines_wstd(i+7+length(lam)+1));
  ac_wstd(2,i) = str2num(tmp_wstd(9:14));
  bc_wstd(2,i) = str2num(tmp_wstd(19:24));



% cyanobacteria
  tmp_mean = char(tlines_mean(i+7+2*length(lam)+2));
  ac_mean(3,i) = str2num(tmp_mean(9:14));
  bc_mean(3,i) = str2num(tmp_mean(19:24));

  tmp_med = char(tlines_med(i+7+2*length(lam)+2));
  ac_med(3,i) = str2num(tmp_med(9:14));
  bc_med(3,i) = str2num(tmp_med(19:24));

  tmp_wstd = char(tlines_wstd(i+7+2*length(lam)+2));
  ac_wstd(3,i) = str2num(tmp_wstd(9:14));
  bc_wstd(3,i) = str2num(tmp_wstd(19:24));


% coccolithpohres

  tmp_mean = char(tlines_mean(i+7+3*length(lam)+3));
  ac_mean(4,i) = str2num(tmp_mean(9:14));
  bc_mean(4,i) = str2num(tmp_mean(19:24));

  tmp_med = char(tlines_med(i+7+3*length(lam)+3));
  ac_med(4,i) = str2num(tmp_med(9:14));
  bc_med(4,i) = str2num(tmp_med(19:24));

  tmp_wstd = char(tlines_wstd(i+7+3*length(lam)+3));
  ac_wstd(4,i) = str2num(tmp_wstd(9:14));
  bc_wstd(4,i) = str2num(tmp_wstd(19:24));

end 


%% compute standard devation for each PFT

ac_std = ac_wstd - ac_mean;
bc_std = bc_wstd - bc_mean;

% only allow IOPs with non-zero standard deviation to be used for x0

ac_x = reshape(ac_med',[4*length(lam),1]);
bc_x = reshape(bc_med',[4*length(lam),1]);
ac_std_x =  reshape(ac_std',[4*length(lam),1]);
bc_std_x = reshape(bc_std',[4*length(lam),1]);

ac_vals = ac_x(find(ac_std_x>0));
bc_vals = bc_x(find(bc_std_x>0));

x0 = [ac_x(find(ac_std_x>0));bc_x(find(bc_std_x>0))];
x0_err = [ac_std_x(find(ac_std_x>0));bc_std_x(find(bc_std_x>0))];

IOPsfull = [ac_x;bc_x];
IOPsfull_std = [ac_std_x;bc_std_x];

obioS.IOPsfull = IOPsfull;
obioS.IOPsfull_std = IOPsfull_std;

% trying x0 as a sscaling factor for each phyto type for abosrption/backscterr
nl425 = find(lam == 425);
x0med = [1;1;1;1;1;1;1;1]; % prior estiamte of state is median of compilation
x0mean = [ac_mean(1,nl425)/ac_med(1,nl425);ac_mean(2,nl425)/ac_med(2,nl425);ac_mean(3,nl425)/ac_med(3,nl425);ac_mean(4,nl425)/ac_med(4,nl425);...
bc_mean(1,nl425)/bc_med(1,nl425);bc_mean(2,nl425)/bc_med(2,nl425);bc_mean(3,nl425)/bc_med(3,nl425);bc_mean(4,nl425)/bc_med(4,nl425)]; % prior estiamte of state is median of compilation
x0_err = [ac_std(1,nl425)/ac_med(1,nl425),ac_std(2,nl425)/ac_med(2,nl425),ac_std(3,nl425)/ac_med(3,nl425),ac_std(4,nl425)/ac_med(4,nl425),...
bc_std(1,nl425)/bc_med(1,nl425),bc_std(2,nl425)/bc_med(2,nl425),bc_std(3,nl425)/bc_med(3,nl425),bc_std(4,nl425)/bc_med(4,nl425)]';

flag_static = ones(length(x0med),1); % flag for whether ac/bc is an optimizable paramter or static. 1->optimize, 0->static
flag_static(find(x0_err == 0)) = 0;
x0med(find(flag_static == 0)) = []
x0mean(find(flag_static == 0)) = []
x0_err(find(flag_static == 0)) = [];


% creat standard error function
stderr = @(x) std(x)/sqrt(length(x));

%% load PAR data

path_par = strcat(wkdir,'/BGC_ARGO_data/PAR_08012018.txt');
PAR_tot = 0;
chl_obs_tot = 0;
chl_obs_std_tot = 0;
PARmax_tot=0;
depth_tot = 0;
PAR_std_tot = 0;
chl_tot = 0;
uEinm2stoEinm2d = (10^-6)*(24*60*60);
for b =1:length(basin_nms);
for s=1:length(seasons);
  season = char(seasons(s));
% load corresponding PAR field
  addpath ~/MATLAB/GSW ~/MATLAB/GSW/html ~/MATLAB/GSW/thermodynamics_from_t ~/MATLAB/GSW/pdf ~/MATLAB/GSW/library
  opts = detectImportOptions(path_par);
  opts.SelectedVariableNames = {'LATITUDE','LONGITUDE','PRES','PAR','BASIN','DATE','CYCLE','FLOAT_WMO'};
  T = readtable(path_par,opts);
  LAT_PAR= table2array(T(:,1));
  LON_PAR= table2array(T(:,2));
  PRES_PAR = table2array(T(:,3));
  PAR_data = table2array(T(:,4))*uEinm2stoEinm2d;
  DATE_PAR = table2array(T(:,6));
  PROF_PAR = table2array(T(:,7));
  FLOAT_PAR = table2array(T(:,8));
  BASIN_PAR = table2array(T(:,5));
  DEPTH_PAR = -gsw_z_from_p(PRES_PAR,LAT_PAR);
  [year,month,day] = ymd(DATE_PAR);
  cnt = 1;
  parbasin = []; % need to reset arrays to empty each iteration
  depthbasin = [];
  monthbasin = [];
  latbasin = [];
  lonbasin = [];
  for i=1:length(PAR_data);
    if strcmp(char(BASIN_PAR(i)),char(basin_nms(b))) == 1;
      parbasin(cnt) = PAR_data(i);
      depthbasin(cnt) = DEPTH_PAR(i);
      monthbasin(cnt) = month(i);
      latbasin(cnt) = LAT_PAR(i);
      lonbasin(cnt) = LON_PAR(i);
      floatbasin(cnt) = FLOAT_PAR(i);
      profbasin(cnt) = PROF_PAR(i);


      cnt = cnt+1;
    end
  end

  latmin = min(latbasin);
  latmax = max(latbasin);
  lonmin = min(lonbasin);
  lonmax = max(lonbasin);

%% process seasonal averages if option is ued
  cntseason = 1;
  parbasin_season = []; % need to reset arrays to empty each iteration
  depthbasin_season = [];
%%% take seasonal arrays
  for j=1:length(parbasin);
    if strcmp(season,'DJF') == 1;
      if monthbasin(j) <3 || monthbasin(j) == 12;
        parbasin_season(cntseason) = parbasin(j);
        depthbasin_season(cntseason) = depthbasin(j);
        cntseason = cntseason+1;
      end
    elseif strcmp(season,'MAM') == 1;
      if monthbasin(j) >=3 && monthbasin(j)<6 ;
        parbasin_season(cntseason) = parbasin(j);
        depthbasin_season(cntseason) = depthbasin(j);
        cntseason = cntseason+1;
      end
    elseif strcmp(season,'JJA') == 1;
      if monthbasin(j) >=6 && monthbasin(j)<9 ;
        parbasin_season(cntseason) = parbasin(j);
        depthbasin_season(cntseason) = depthbasin(j);
        cntseason = cntseason+1;
      end
    elseif strcmp(season,'SON') == 1;
      if monthbasin(j) >=9 && monthbasin(j)<12 ;
        parbasin_season(cntseason) = parbasin(j);
        depthbasin_season(cntseason) = depthbasin(j);
        cntseason = cntseason+1;
      end
    end
  end
  par_data = parbasin_season;
  depth_par = depthbasin_season;

  edges = (0:5:max(depth_par)); % edges of bins
  [~,~,loc]=histcounts(depth_par,edges); % number of depths per bin
  par_data(find(loc==0)) = []; % remove any bins where there are no PAR values
  depth_par(find(loc==0)) = []; % remove any bins where there are no PAR values
  loc(find(loc==0)) = [];% remove any bins where there are no PAR values
  depth_par_bin = accumarray(loc(:),depth_par(:),[],@mean);
  par_bin = accumarray(loc(:),par_data(:),[],@mean);% depth-binned mean
  par_binstd = accumarray(loc(:),par_data(:),[],stderr);% depth-binned standard error

  par_bin(find(depth_par_bin==0)) = []; % remove indices where there were no samples
  par_binstd(find(depth_par_bin==0)) = []; % remove indices where there were no samples
  depth_par_bin(find(depth_par_bin==0)) = []; % remove indices without samples;
  PAR_comp = par_bin;
  PAR_comp_std = par_binstd
  depth_comp = depth_par_bin;

  PAR_comp = interp1(depth_comp,PAR_comp,depth); % convert PAR to modelE grid'
  PAR_comp_std = interp1(depth_comp,PAR_comp_std,depth);
  obioS.PARmat(:,b,s) = PAR_comp;
  obioS.PARstdmat(:,b,s) = PAR_comp_std;
  PARmax(1:length(find(depth<200))) = nanmean(PAR_comp(find(depth<200)));
  PARmax = PARmax(:);
  PAR_tot = vertcat(PAR_tot,PAR_comp(find(depth<200)));
  PARmax_tot = vertcat(PARmax_tot,PARmax);
  PAR_std_tot = vertcat(PAR_std_tot,PAR_comp_std(find(depth<200)));
  depth_tot = vertcat(depth_tot,depth(find(depth<200)));


  opts = detectImportOptions(path_chl_obs);
  opts.SelectedVariableNames = {'LATITUDE','LONGITUDE','PRES','CHLA_CALIBRATED','BASIN','DATE','CYCLE','FLOAT_WMO'};
  T = readtable(path_chl_obs,opts);
  LAT_CHL= table2array(T(:,1));
  LON_CHL= table2array(T(:,2));
  PRES_CHL = table2array(T(:,3));
  CHL_data = table2array(T(:,4));
  DATE_CHL = table2array(T(:,6));
  PROF_CHL = table2array(T(:,7));
  FLOAT_CHL = table2array(T(:,8));
  BASIN_CHL = table2array(T(:,5));


  DEPTH_CHL = -gsw_z_from_p(PRES_CHL,LAT_CHL);

  [year,month,day] = ymd(DATE_CHL);
  cnt = 1;
  chlbasin = []; % need to reset arrays to empty each iteration
  depthbasin = [];
  monthbasin = [];
  latbasin = [];
  lonbasin = [];
  for i=1:length(CHL_data);
    if strcmp(char(BASIN_CHL(i)),char(basin_nms(b))) == 1;
      chlbasin(cnt) = CHL_data(i);
      depthbasin(cnt) = DEPTH_CHL(i);
      monthbasin(cnt) = month(i);
      latbasin(cnt) = LAT_CHL(i);
      lonbasin(cnt) = LON_CHL(i);
      floatbasin(cnt) = FLOAT_CHL(i);
      profbasin(cnt) = PROF_CHL(i);


      cnt = cnt+1;
    end
  end



  cntseason = 1;
  chlbasin_season = []; % need to reset arrays to empty each iteration
  depthbasin_season = [];
%%% take seasonal arrays
  for j=1:length(chlbasin);
    if strcmp(season,'DJF') == 1;
      if monthbasin(j) <3 || monthbasin(j) == 12;
        chlbasin_season(cntseason) = chlbasin(j);
        depthbasin_season(cntseason) = depthbasin(j);
        cntseason = cntseason+1;
      end
    elseif strcmp(season,'MAM') == 1;
      if monthbasin(j) >=3 && monthbasin(j)<6 ;
        chlbasin_season(cntseason) = chlbasin(j);
        depthbasin_season(cntseason) = depthbasin(j);
        cntseason = cntseason+1;
      end
    elseif strcmp(season,'JJA') == 1;
      if monthbasin(j) >=6 && monthbasin(j)<9 ;
        chlbasin_season(cntseason) = chlbasin(j);
        depthbasin_season(cntseason) = depthbasin(j);
        cntseason = cntseason+1;
      end
    elseif strcmp(season,'SON') == 1;
      if monthbasin(j) >=9 && monthbasin(j)<12 ;
        chlbasin_season(cntseason) = chlbasin(j);
        depthbasin_season(cntseason) = depthbasin(j);
        cntseason = cntseason+1;
      end
    end
  end
  chl_data = chlbasin_season;
  depth_chl = depthbasin_season;




%% bin CHL every 5 m

  edges = (0:5:max(depth_chl)); % edges of bins
  [~,~,loc]=histcounts(depth_chl,edges); % number of depths per bin
  chl_data(find(loc==0)) = []; % remove any bins where there are no CHL values
  depth_chl(find(loc==0)) = []; % remove any bins where there are no CHL values
  loc(find(loc==0)) = [];% remove any bins where there are no CHL values
  depth_chl_bin = accumarray(loc(:),depth_chl(:),[],@mean);
  chl_bin = accumarray(loc(:),chl_data(:),[],@mean);% depth-binned mean
  chl_binstd = accumarray(loc(:),chl_data(:),[],@std);% depth-binned standard deviation
  chl_bin(find(depth_chl_bin==0)) = []; % remove indices where there were no samples
  chl_binstd(find(depth_chl_bin==0)) = []; % remove indices where there were no samples
  depth_chl_bin(find(depth_chl_bin==0)) = []; % remove indices without samples;
  chl_obs = chl_bin;
  depth_obs_chl = depth_chl_bin;

  chl_comp = interp1(depth_obs_chl,chl_obs,depth); % convert PAR to modelE grid'
  chl_comp_std = interp1(depth_obs_chl,chl_binstd,depth);
  obioS.chlobsmat(:,b,s) = chl_comp;
  obioS.chlobsstdmat(:,b,s) = chl_comp_std;
  chl_obs_tot = vertcat(chl_obs_tot,chl_comp(find(depth<200)));
  chl_obs_std_tot = vertcat(chl_obs_std_tot,chl_comp_std(find(depth<200)));



% proecess model fields

  path_irr.Es = strcat(path_irr_seas,'oij_Esrefn/', ...
                           char(seasons(s)),yravg,'.oij_Esrefn',runID,'.nc');
  path_irr.Ed = strcat(path_irr_seas,'oij_Edrefn/', ...
                           char(seasons(s)),yravg,'.oij_Edrefn',runID,'.nc');
  path_irr.solz = strcat(path_irr_seas,'oij_solzn/', ...
                           char(seasons(s)),yravg,'.oij_solzn',runID,'.nc');

  path_acdom = strcat(pathacdom,'/AQUA_MODIS.',char(acdom_seas(s)),'.IOP.adg_443.4km.nc');

  chl_dir = [path_chl_seas,char(seasons(s)),yravg,'.obio_ijl',runID,'.nc'];

  lato = ncread(path_irr.Es,'lato');
  lono = ncread(path_irr.Es,'lono');
  zoc = ncread(chl_dir,'zoc');

  dir_rad_sf = ncread(path_irr.Ed,'oij_Edrefn'); % direct radiation
  dif_rad_sf = ncread(path_irr.Es,'oij_Esrefn'); % diffuse radiation
  cosz = ncread(path_irr.solz,'oij_solzn');


  diat = ncread(chl_dir,'diatn'); % diatoms
  cyan = ncread(chl_dir,'cyann'); % cyanobacteria
  chlo = ncread(chl_dir,'chlon'); % chlorophytes
  cocc = ncread(chl_dir,'coccn'); % coccolithophores     chl = diat+cyan+chlo+cocc;
  obio_P3d = cat(4,diat,chlo,cyan,cocc); % phytoplanhkotn array for obio_edeu (lat/lon,depth,nchl);
  tot_chl_3d = sum(obio_P3d,4);
  nchl = length(squeeze(obio_P3d(1,1,1,:)));

  acdom450all = ncread(path_acdom,'adg_443');% in m^-1
  latmodis = ncread(path_acdom,'lat');
  lonmodis = ncread(path_acdom,'lon');
  acdom450all = flip(acdom450all,2);
  latmodis = flip(latmodis);


  jmin = find(abs(latmin-lato) == min(abs(latmin-lato)));
  imin = find(abs(lonmin-lono) == min(abs(lonmin-lono)));
  jmax = find(abs(latmax-lato) == min(abs(latmax-lato)));
  imax = find(abs(lonmax-lono) == min(abs(lonmax-lono)));

  imax = min(imax);
  jmax = min(jmax);
  imin = min(imin);
  jmin = min(jmin);

  jminmodis = find(abs(latmin-latmodis) == min(abs(latmin-latmodis)));
  iminmodis = find(abs(lonmin-lonmodis) == min(abs(lonmin-lonmodis)));
  jmaxmodis = find(abs(latmax-latmodis) == min(abs(latmax-latmodis)));
  imaxmodis = find(abs(lonmax-lonmodis) == min(abs(lonmax-lonmodis)));

  imaxmodis = min(imaxmodis);
  jmaxmodis = min(jmaxmodis);
  iminmodis = min(iminmodis);
  jminmodis = min(jminmodis);


  dir_rad_sf = dir_rad_sf(imin:imax,jmin:jmax);
  dir_rad_sf = nanmean(dir_rad_sf(:));
  dif_rad_sf = dif_rad_sf(imin:imax,jmin:jmax);
  dif_rad_sf = nanmean(dif_rad_sf(:));
  cosz = cosz(imin:imax,jmin:jmax);
  cosz = nanmean(cosz(:));


  obio_P = obio_P3d(imin:imax,jmin:jmax,:,:);
  obio_P = squeeze(nanmean(obio_P,[1,2]));
  tot_chl = sum(obio_P,2);

  acdom450 = acdom450all(iminmodis:imaxmodis,jminmodis:jmaxmodis);
  acdom450 = nanmean(acdom450(:));


  obioS.Edmat(b,s) = dir_rad_sf;
  obioS.Esmat(b,s) = dif_rad_sf;
  obioS.coszmat(b,s) = cosz;
  obioS.chlmat(:,b,s) = tot_chl;
  obioS.obio_Pmat(b,s,:,:) = obio_P;
  obioS.nchl = nchl;
  obioS.acdom450mat(b,s) = acdom450;
  chl_tot = vertcat(chl_tot,tot_chl);
end % over seaons
end % over basins

PAR_tot = PAR_tot(2:end);
PAR_std_tot = PAR_std_tot(2:end);
depth_tot = depth_tot(2:end);
PARmax_tot(1:length(PAR_tot)) = 0.5*8.4757; % from nanmean(PAR_tot(2:end)) from the all_regions experiment
PARmax_tot(1:length(PAR_tot)) = 0.1*8.4757+2.6; % maximum uncertainty reported by Organelli et al., 2017
PARmax_tot(1:length(PAR_tot)) = 0.1*8.4757+0.22; % maximum uncertainty reported by Organelli et al., 2017
PARmax_tot = PARmax_tot(:);

obioS.PARtotNAN = PAR_tot;
depth_tot = depth_tot(~isnan(PAR_tot));
PAR_std_tot = PAR_std_tot(~isnan(PAR_tot));
PAR_tot = PAR_tot(~isnan(PAR_tot));
PARmax_tot = PARmax_tot(~isnan(PAR_tot));


obioS.PARtot = PAR_tot; 
obioS.PARmaxtot = PARmax_tot;
wgt = PARmax_tot;
Cf = diag(wgt).^2;
obioS.lato = lato;
obioS.lono = lono;
obioS.zoc = zoc;



%% log transform prior estaimte of state vector and its uncertainty
% This assumes that x0 is lognormally dstirbuted with the 
% mean being the prior esimtate of x0, and the standard deviation being
% the standrad deviation from the IOP compilation


x0_err = sqrt(log(1+(x0_err./x0mean).^2)); % standard deviation of normal distirntuion (log of lognormal dsitirbution)
x0 = log(x0med) ; % mean  of normal distribution is log of median of the lognormal distirbution
C0=diag(x0_err.^2);


% initial guess equals prior esitmate

xk0 = x0;
p.x0 = x0;
p.C0 = C0;
p.Cf = Cf;
p.x0_err = x0_err;
fprintf('starting optimziation \n');
tic



[x,fval,exitflag,output] = minimizefIOPs(xk0);;

toc

% save obio_rad_off output and IOPs

[f,freal,PARmat_est,PARmat_real_est] = obio_IOPs_main_opt_fbnd(x)
[f0,f0real,PARmat0_est,PARmat0_real_est] = obio_IOPs_main_opt_fbnd(x0);
PAR_bestfit = f;
PAR_guess = f0;
PAR_bestfit_real = freal;
PAR_guess_real = f0real;
PARmat = obioS.PARmat;


%% compute PAR from old IOPs

path_acbc_old = prof_dir_old;


fid = fopen(path_acbc_old);
tline = fgetl(fid);



tlines = cell(0,1);

while ischar(tline);
  tlines{end+1,1} = tline;
  tline = fgetl(fid);
end

fclose(fid);


% assign chl-specific IOPs

for i=1:length(lam);

% diatoms
  tmp = char(tlines(i+7));
  ac_old(1,i) = str2num(tmp(9:14));
  bc_old(1,i) = str2num(tmp(19:24));

% chlorophytes
  tmp = char(tlines(i+7+length(lam)+1));
  ac_old(2,i) = str2num(tmp(9:14));
  bc_old(2,i) = str2num(tmp(19:24));

% cyanobacteria
  tmp = char(tlines(i+7+2*length(lam)+2));
  ac_old(3,i) = str2num(tmp(9:14));
  bc_old(3,i) = str2num(tmp(19:24));

% coccolithophores
  tmp = char(tlines(i+7+3*length(lam)+3));
  ac_old(4,i) = str2num(tmp(9:14));
  bc_old(4,i) = str2num(tmp(19:24));


end 

ac_x_old = reshape(ac_old',[4*length(lam),1]);
bc_x_old = reshape(bc_old',[4*length(lam),1]);


IOPsfullold = [ac_x_old;bc_x_old];
obioS.IOPsfull = IOPsfullold;

[f0old,f0realold,PARmat0_est_old,PARmat0_real_est_old] = obio_IOPs_main_opt_fbnd(x0);

PAR_old = f0old;
PAR_old_real = f0realold;
chlmat = obioS.chlmat;
chlobsmat = obioS.chlobsmat;
chlobsstdmat = obioS.chlobsstdmat;
cd(strcat(wkdir,'/IOP_opt_results'));
save('IOP_opt_results.mat','x0','x0_err','x','PAR_bestfit','PAR_tot','depth_tot','seasons','basin_nms','Y','Proc','PAR_guess','PAR_bestfit_real','PAR_guess_real','PARmat',...
'PARmat_est','PARmat_real_est','PARmat0_est','PARmat0_real_est','PARmat0_est_old','PARmat0_real_est_old','PAR_old','PAR_old_real','PAR_std_tot','chl_tot','chl_obs_tot',...
'chlmat','chlobsmat','chlobsstdmat');
cd(wkdir);
