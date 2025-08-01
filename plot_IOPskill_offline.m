clear all
close all
clc;
set(0,'defaultAxesFontSize',12);
seasons = {'DJF','MAM','JJA','SON'};
basin_nms = {'NASTG','SASTG','SPSTG','EQNASTZ','LAS','IRM','ICB','ATL','ATOI','IND'}
obioS.basin_nms = basin_nms;
obioS.seasons = seasons;
wkdir = pwd;
location = 'all_regions'
filenames = {'IOP_opt_results.mat','IOP_opt_results_ccdom.mat'}
expms = {'base','ccdom'}

model_output = 'selected_modelE_arrays_v2_2'
yravg=  '2162-2171' % averaging period for yearly averaged model output
runID = 'E21obio12_wPARfx' % runID for yearly averaged model output
% load IOP optimization results

depth = ncread(strcat(wkdir,'/',model_output,'/seasonal_ACC_files/SON',yravg,'.obio_ijl',runID,'.nc'),'zoc');
depth = depth(find(depth<200));
for ex = 1:length(expms);

  cd(['IOP_opt_results/',location]);
  filename = filenames{ex}
  load(filename);
  cd(wkdir)

  x = exp(x(:));
  x0 = exp(x0(:));
% backscattering to total scattering ratios
  bbc = [0.002;0.00071;0.0032;0.00071];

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

%path_acbc = 'acbc25b.dat';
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


  ac_x = ac_med.*x(1:4);
  bc_x = bc_med;
  bc_x(1:3,:) = bc_x(1:3,:).*x(5:7); 

  ac_x0 = ac_med.*x0(1:4);
  bc_x0 = bc_med;
  bc_x0(1:3,:) =bc_x0(1:3,:).*x0(5:7);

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



  RMSE_old_global(ex) = sqrt(sum((PAR_old - PAR_tot).^2)/length(PAR_old));
  RMSE_guess_global(ex) = sqrt(sum((PAR_guess- PAR_tot).^2)/length(PAR_guess));
  RMSE_new_global(ex) = sqrt(sum((PAR_bestfit - PAR_tot).^2)/length(PAR_bestfit));

  bias_old_global(ex) = mean(PAR_old - PAR_tot);
  bias_guess_global(ex) = mean(PAR_guess - PAR_tot);
  bias_new_global(ex) = mean(PAR_bestfit - PAR_tot);

  n1 = ceil(length(basin_nms)/4);
  n2 = floor(length(basin_nms)/4);
  
  cd(['IOP_opt_results/',location]);

  clseas = {'r','b','g','k'};
  for b =1:length(basin_nms);
  for s = 1:length(seasons);



  PAR_old_temp = PARmat0_est_old(1:length(depth),b,s);
  PAR_bestfit_temp = PARmat_est(1:length(depth),b,s);
  PAR_guess_temp = PARmat0_est(1:length(depth),b,s);

  
  PAR_obs = PARmat(1:length(depth),b,s);
  RMSE_old(ex,s,b) = sqrt(sum((PAR_old_temp - PAR_obs).^2)/length(PAR_old_temp));
  RMSE_guess(ex,s,b) = sqrt(sum((PAR_guess_temp - PAR_obs).^2)/length(PAR_guess_temp));
  RMSE_new(ex,s,b) = sqrt(sum((PAR_bestfit_temp - PAR_obs).^2)/length(PAR_bestfit_temp));

  bias_old(ex,s,b) = mean(PAR_old_temp - PAR_obs);
  bias_guess(ex,s,b) = mean(PAR_guess_temp - PAR_obs);
  bias_new(ex,s,b) = mean(PAR_bestfit_temp - PAR_obs);


  end
  end
  cd(wkdir)

end

% global skill metrics
figure(1);

RMSE_old_global = RMSE_old_global(:);
RMSE_guess_global = RMSE_guess_global(:);
RMSE_new_global = RMSE_new_global(:);
p = 1;
subplot(n1,n1+1,p);
b = bar([RMSE_old_global;RMSE_guess_global;RMSE_new_global]);
b(1).FaceColor = 'k';
set(gca,'xticklabel',{}); 
ylim([0 6]);

figure(2);

bias_old_global = bias_old_global(:);
bias_guess_global = bias_guess_global(:);
bias_new_global = bias_new_global(:);
p = 1;
subplot(n1,n1+1,p);
b = bar([bias_old_global;bias_guess_global;bias_new_global]);
b(1).FaceColor = 'k';
set(gca,'xticklabel',{});
ylim([-5 5]);
set(gca,'ytick',[-5 -3 -1 1 3 5]);
set(gca,'yticklabel',{-5,-3,-1,1,3,5});

for b = 1:length(basin_nms);

  p = p + 1;
  RMSE_old_tmp = RMSE_old(:,:,b);
  RMSE_guess_tmp = RMSE_guess(:,:,b);
  RMSE_new_tmp = RMSE_new(:,:,b);

  bias_old_tmp = bias_old(:,:,b);
  bias_guess_tmp = bias_guess(:,:,b);
  bias_new_tmp = bias_new(:,:,b);

  RMSE_tot = [RMSE_old_tmp;RMSE_guess_tmp;RMSE_new_tmp];
  bias_tot = [bias_old_tmp;bias_guess_tmp;bias_new_tmp];

  figure(1)
  subplot(n1,n1+1,p);
  b = bar(RMSE_tot,'grouped');

  b(1).FaceColor = 'r';
  b(2).FaceColor = 'b';
  b(3).FaceColor = 'g';
  b(4).FaceColor = 'm';
  set(gca,'xticklabel',{});
  ylim([0 10]);


  if p == 4;
    set(b, {'DisplayName'}, {'DJF','MAM','JJA','SON'}')
    lg = legend;
    lg.FontSize = 6;
    %lg.Orientation = 'horizontal'
    lg.Location = 'best'
    legend show;
  end

  figure(2)
  subplot(n1,n1+1,p);
  b = bar(bias_tot,'grouped');

  b(1).FaceColor = 'r';
  b(2).FaceColor = 'b';
  b(3).FaceColor = 'g';
  b(4).FaceColor = 'm';
  set(gca,'xticklabel',{});
  ylim([-5 5]);
  set(gca,'ytick',[-5 -3 -1 1 3 5]);
  set(gca,'yticklabel',{-5,-3,-1,1,3,5});


  if p == 8;
    set(b, {'DisplayName'}, {'DJF','MAM','JJA','SON'}')
    lg = legend;
    lg.FontSize = 6;
    %lg.Orientation = 'horizontal'
    lg.Location = 'best'
    legend show;
  end

end

cd(['IOP_opt_results/allIOPs']);
saveas(figure(1),['RMSE_bar_offline.pdf'])
saveas(figure(2),['bias_bar_offline.pdf']);
cd(wkdir)
