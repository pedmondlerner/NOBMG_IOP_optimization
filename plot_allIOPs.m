clear all
close all
clc;
set(0,'defaultAxesFontSize',20);
wkdir = pwd;
cd(wkdir)

bbc = [0.002;0.00071;0.0032;0.00071];

% load IOP profiles

svname = 'old'

prof_dir = strcat(wkdir,'/IOP_profiles/IOP_oldxsd.dat');
prof_dir = strcat(wkdir,'/IOP_profiles/IOP_median.dat');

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

nl450 = find(lam == 450);
obioS.lam = lam;
obioS.fEd = fEd;
obioS.fEs = fEs;
%% read in chl-specific IOPs from offline file

%path_acbc = 'acbc25b.dat';
path_acbc_mean = prof_dir;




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

  tmpw = char(tlines_w(i+6));
  aw(i) = str2num(tmpw(15:20));
  bw(i) = str2num(tmpw(25:30));
% chlorophytes
  tmp_mean = char(tlines_mean(i+7+length(lam)+1));
  ac_mean(2,i) = str2num(tmp_mean(9:14));
  bc_mean(2,i) = str2num(tmp_mean(19:24));

% cyanobacteria
  tmp_mean = char(tlines_mean(i+7+2*length(lam)+2));
  ac_mean(3,i) = str2num(tmp_mean(9:14));
  bc_mean(3,i) = str2num(tmp_mean(19:24));

% coccolithpohres

  tmp_mean = char(tlines_mean(i+7+3*length(lam)+3));
  ac_mean(4,i) = str2num(tmp_mean(9:14));
  bc_mean(4,i) = str2num(tmp_mean(19:24));


end 

Sdom = 0.014
cdiv = 0.25; % multiply this by each phytoplankotn group so that total chl = 1 mg/m3
for i=1:length(lam);
% acdom at 1 mg chl/m3

  acdom(i) = 0.2*(aw(nl450)+cdiv*(ac_mean(1,nl450)+ac_mean(2,nl450)+ac_mean(3,nl450)+ac_mean(4,nl450)))*exp(-Sdom*(lam(i)-450));

end


clrs = {'r','b','k','g'};
% plot 
cd(['IOP_opt_results/allIOPs']);
for i=1:4;
figure(1);
plot(lam(3:end-1),ac_mean(i,3:end-1),'color',char(clrs{i}),'linewidth',2);hold on;

figure(2);
plot(lam(3:end-1),bc_mean(i,3:end-1),'color',char(clrs{i}),'linewidth',2);hold on;
end

figure(1);
plot(lam(3:end-1),acdom(3:end-1),'color','m','linewidth',2);hold on;
plot(lam(3:end-1),aw(3:end-1)./10,'color','c','linewidth',2);
%legend('diatoms','chlorophytes','cyanobacteria','coccolithophores','CDOM','seawater/10','location','best');
legend off
saveas(figure(1),['IOPall_absorption_',svname,'.pdf']);

figure(2);
plot(lam(3:end-1),bw(3:end-1).*10,'color','c','linewidth',2);
%legend('diatoms','chlorophytes','cyanobacteria','coccolithophores','seawaterx10','location','best');
legend off
saveas(figure(2),['IOPall_scatter_',svname,'.pdf']);

for i=1:4;
figure(3);
plot(lam(3:end-1),ac_mean(i,3:end-1),'color',char(clrs{i}),'linewidth',2);hold on;

figure(4);
plot(lam(3:end-1),bc_mean(i,3:end-1),'color',char(clrs{i}),'linewidth',2);hold on;
end

legend off
saveas(figure(3),['IOPphyto_absorption_',svname,'.pdf']);

legend off
saveas(figure(4),['IOPphyto_scatter_',svname,'.pdf']);
cd(wkdir)

