clear all
close all
clc;
set(0,'defaultAxesFontSize',20);
seasons = {'DJF','MAM','JJA','SON'};
basin_nms = {'NASTG','SASTG','SPSTG','EQNASTZ','LAS','IRM','ICB','ATL','ATOI','IND'}
obioS.basin_nms = basin_nms;
obioS.seasons = seasons;
wkdir = pwd;
location = 'all_regions'
filename = 'IOP_opt_results.mat'
filename_mcdom = 'IOP_opt_results_ccdom.mat'
expm = 'allopt'
wkdir = pwd

model_output = 'selected_modelE_arrays_v2_2'
yravg=  '2162-2171' % averaging period for yearly averaged model output
runID = 'E21obio12_wPARfx' % runID for yearly averaged model output
% load IOP optimization results

cd(['IOP_opt_results/',location]);

load(filename_mcdom);
x_mcdom = exp(x(:));
PARmat_est_mcdom = PARmat_est;
chlmat_mcdom = chlmat;
load(filename);
x = exp(x(:));
x0 = exp(x0(:));
cd(wkdir)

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
bc_x = bc_x.*x(5:8); 

ac_x_mcdom = ac_med.*x_mcdom(1:4);
bc_x_mcdom = bc_med;
bc_x_mcdom = bc_x_mcdom.*x_mcdom(5:8);

ac_x0 = ac_med.*x0(1:4);
bc_x0 = bc_med;
bc_x0 = bc_x0.*x0(5:8);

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


clrs = {'r','b','k','g'};
% plot 
cd(['IOP_opt_results/',location]);
for i=1:4;
figure(1);
plot(lam(3:end-1),ac_x(i,3:end-1),'color',char(clrs{i}),'linewidth',2);hold on;
plot(lam(3:end-1),ac_x_mcdom(i,3:end-1),'color',char(clrs{i}),'Linestyle','--','HandleVisibility','off','linewidth',2);hold on;
plot(lam(3:end-1),ac_old(i,3:end-1),'color',char(clrs{i}),'Linestyle','-.','HandleVisibility','off','linewidth',2);hold on;

figure(2);
plot(lam(3:end-1),bbc(i).*bc_x(i,3:end-1),'color',char(clrs{i}),'linewidth',2);hold on;
plot(lam(3:end-1),bbc(i).*bc_x_mcdom(i,3:end-1),'color',char(clrs{i}),'Linestyle','--','HandleVisibility','off','linewidth',2);hold on;
plot(lam(3:end-1),bbc(i).*bc_old(i,3:end-1),'color',char(clrs{i}),'Linestyle','-.','HandleVisibility','off','linewidth',2);hold on;
end

figure(1);
%legend('diatoms','chlorophytes','cyanobacteria','coccolithophores');
saveas(figure(1),['IOPopt_absorption',expm,'.pdf']);

figure(2);
%legend('diatoms','chlorophytes','cyanobacteria','coccolithophores');
saveas(figure(2),['IOPopt_backscatter',expm,'.pdf']);
cd(wkdir)


% plot PAR
depth = ncread(strcat(wkdir,'/',model_output,'/seasonal_ACC_files/SON',yravg,'.obio_ijl',runID,'.nc'),'zoc');

chlmat = reshape(chlmat,[length(depth),length(basin_nms),length(seasons)]);

depth = depth(find(depth<200));



RMSE_old = sqrt(sum((PAR_old - PAR_tot).^2)/length(PAR_old));
RMSE_guess = sqrt(sum((PAR_guess - PAR_tot).^2)/length(PAR_guess));
RMSE_new = sqrt(sum((PAR_bestfit - PAR_tot).^2)/length(PAR_bestfit));

bias_old = mean(PAR_old - PAR_tot);
bias_guess = mean(PAR_guess - PAR_tot);
bias_new = mean(PAR_bestfit - PAR_tot);

cd(['IOP_opt_results/',location]);

clseas = {'r','b','g','k'};
for b =1:length(basin_nms);
for s = 1:length(seasons);




figure(3);
plot(squeeze(PARmat(1:length(depth),b,s)),depth,':','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat_est(1:length(depth),b,s)),depth,'-','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat_est_mcdom(1:length(depth),b,s)),depth,'--','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat0_est_old(1:length(depth),b,s)),depth,'-.','color',char(clseas(s)),'linewidth',3);hold on;
set(gca,'ydir','reverse');
saveas(figure(3),['IOPopt_PAR_',expm,'_',char(basin_nms(b)),'.pdf'])

figure(4);
plot(squeeze(PARmat(1:length(depth),b,s))./squeeze(PARmat(1,b,s)),depth,':','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat_est(1:length(depth),b,s))./squeeze(PARmat_est(1,b,s)),depth,'-','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat_est_mcdom(1:length(depth),b,s))./squeeze(PARmat_est_mcdom(1,b,s)),depth,'--','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat0_est_old(1:length(depth),b,s))./squeeze(PARmat0_est_old(1,b,s)),depth,'-.','color',char(clseas(s)),'linewidth',3);hold on;
set(gca,'ydir','reverse');
saveas(figure(4),['IOPopt_fPAR_',expm,'_',char(basin_nms(b)),'.pdf'])

figure(6);
plot(squeeze(PARmat_est(1:length(depth),b,s))-squeeze(PARmat(1:length(depth),b,s)),depth,'-','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat_est_mcdom(1:length(depth),b,s))-squeeze(PARmat(1:length(depth),b,s)),depth,'--','color',char(clseas(s)),'linewidth',3);hold on
plot(squeeze(PARmat0_est_old(1:length(depth),b,s))-squeeze(PARmat(1:length(depth),b,s)),depth,'-.','color',char(clseas(s)),'linewidth',3);hold on;
set(gca,'ydir','reverse');
saveas(figure(6),['IOPopt_PAR_',expm,'_',char(basin_nms(b)),'_bias.pdf'])

figure(7);
plot(squeeze(PARmat_est(1:length(depth),b,s))./squeeze(PARmat_est(1,b,s))-squeeze(PARmat(1:length(depth),b,s))./squeeze(PARmat(1,b,s)),depth,'-','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat_est_mcdom(1:length(depth),b,s))./squeeze(PARmat_est_mcdom(1,b,s))-squeeze(PARmat(1:length(depth),b,s))./squeeze(PARmat(1,b,s)),depth,'--','color',char(clseas(s)),'linewidth',3);hold on;
plot(squeeze(PARmat0_est_old(1:length(depth),b,s))./squeeze(PARmat0_est_old(1,b,s))-squeeze(PARmat(1:length(depth),b,s))./squeeze(PARmat(1,b,s)),depth,'-.','color',char(clseas(s)),'linewidth',3);hold on;
set(gca,'ydir','reverse');
saveas(figure(7),['IOPopt_fPAR_',expm,'_',char(basin_nms(b)),'_bias.pdf'])

end
close all
end
cd(wkdir)

cd(['IOP_opt_results/',location]);
figure(5);
plot(Y,'ok','markersize',8);hold on;
saveas(figure(5),['IOPopt_cost_',expm,'.pdf'])
cd(wkdir)

