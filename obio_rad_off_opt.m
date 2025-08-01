function [chl,PAR,depth,actotall,acdomprof,atot,actotlam,acdom,lam] = obio_rad_off_opt(obioS,varargin);

%   obio_rad_off takes offline radiation routines from obio code of modelE.
%   The main radiation code that is used can be found in obio_edeu.f and obio_kpar.f
%   Original code was written by Watson Gregg and Anastasia Romanou.
%   
%   chl : chlorophyll filed used to compute PAR offline (mg chl/m3)
%   PAR : PAR that comes from obesrvations or online model (Ein/m2/d)
%   PAR_off: PAR computed by this function (Ein/m2/d).
%     
%   obio_rad_off(latmin,latmax,lonmin,lonmax,path_chl,path_irr,path_IOPs) takes as inputs netcdf or 
%   .txt file for chlorophyll from path_chl. For path_irr, it only takes
%   as inputs a netcdf file containing surface radiation data (direct+diffuse radiation)/
%   Currenlty only rading BGC_ARGO data from txt file is supported. lat/lon min/max define
%   bounding box where mean-chl vertical profile is used to compute vertical PAR.
%
%   obio_rad_off(latmin,latmax,lonmin,lonmax,path_chl,path_irr,path_IOPs,basin) for observations, must
%   include variable basin to determine where average chl-profiles are sampled from.
%
%   
%   obio_rad_off(latmin,latmax,lonmin,lonmax,path_chl,path_irr,path_IOPs,basin,season) optional argument season
%   to allow for seasonal averages instead of annual. Set to 'DJF','MAM','JJA', or 'SON'
%
%   obio_rad_off(latmin,latmax,lonmin,lonmax,path_chl,path_irr,path_IOPs,basin,season,use_pfun) optional argument use_pfun that 
%   is a logical. If set to 1, phytoplantkon functional groups are used
%   instead of bulk chlorophylll for computing PAR.
%  
%   obio_rad_off(latmin,latmax,lonmin,lonmax,path_chl,path_irr,path_IOPs,basin,season,use_pfun,acbc_ntr) optional argument acbac_ntr to 
%   use phytoplankton funcitoncal gropu ntr absortpion and bacscattering coefficents. 
%   ntr must be 1-4, where 1: diatoms, 2: chlorophytes, 3: cyanobacteria, 4: coccolithophores.
%   
%
%   obio_rad_off(latmin,latmax,lonin,lonmax,path_chl,path_irr,path_IOPs,basin,season,use_pfun,acbc_ntr,save_IOPs_chl) additional optional argument
%   save_IOPs_chl, which can only be used when use_pfun is set to 1. This will save
%   as 4d (lat,lon,depth,lambda) field of chl-specific IOPs, based on the species specific
%   IOPs and total chl field used as arguments. 
%
%   obio_rad_off(latmin,latmax,lonin,lonmax,path_chl,path_irr,path_IOPs,basin,season,use_pfun,acbc_ntr,save_IOPs_chl,chg_sct) additional optional argument
%   to increase backscatter coefficient by a factor chg_sct
%   
%   Note that currently, when using chlorophyll instead of species-specific IOPs, this routine
%   reads that .mat file in the local directory 'IOP_chl', which is a 4d IOP field derived from 
%   modelE run with the ocean carbon cycle. You can instead use your own chl-specific IOP field 
%   which can be made from this function (see above) or from a separate source. However, it must 
%   be saved as a mat file and renamed "IOP_chl.mat", which means you must replace the equivalent .mat
%   file in the local directory. Moreover, the IOPs must have dimensions "lat/lon/depth/lambda), and 
%   must use the same lat/lon grid used by "path_irr." The .mat file must also have an array for the depth
%   levels of the IOPs, which are interpolated onto the depth levels of chlorohyll or phytoplankton funcitonal types.
%


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% read in chl and/or phytoplankton functional type arrays
%%% observations currently from BGC-ARGO

% decide if you are using chl-a or phytoplankton functional types to compute IOPS


path_abw = obioS.path_abw;
path_eda =  obioS.path_eda;

path_basin = obioS.pathchl;
pathacdom = obioS.acdom;
use_acdom_MODIS = obioS.useacdomMODIS;
path_ndet = obioS.path_ndet;
use_pfun = 0;
save_IOPs_chl = 0;
if length(varargin) > 3;
  basin = varargin{4};
end

if length(varargin) > 4;
  season = varargin{5};
end
if length(varargin) > 5; 
  use_pfun = varargin{6};
end

if length(varargin)>6;
  acbc_ntr = varargin{7};
else
  acbc_ntr = 0;
end

if length(varargin)>7;
  save_IOPs_chl = varargin{8};
end

if length(varargin)>8;
  chg_sct = varargin{9};
end

use_ndet = 0;
if length(varargin)>9;
  use_ndet = varargin{10};
end


path_chl = varargin{1};
path_irr = varargin{2};
path_IOPs = varargin{3};

% ensure that if using observations from BGC_ARGO, a basin is chosen

if contains(path_chl,'BGC_ARGO_data');
  if exist('basin','var') ~= 1;
    error('a basin must be used as an argument when computing PAR from BGC_ARGO chl');
  end

end

%path_chl = '/discover/nobackup/plerner/diagnostics/BGC_ARGO_data/CHLA_08012018.txt'

if use_pfun ~= 1;
% set name of chl array here.
  chl_nm = 'CHLA-CALIBRATED' % for BGC-ARGO; units mg chl/m3
end

if use_ndet == 1
  ndet = ncread(path_ndet,'N_det');
end

% extract chlorophyll or phytoplankton arrays

if use_pfun == 1;

  
  if contains(path_chl,'obio') == 1;
    nchl  = obioS.nchl;

  else
    error('for phytoplantkon functional types, currently only reading from model diagnostic is supported');
  end

else;
  if contains(path_chl,'obio') == 1;
    tot_chl_3d = ncread(path_chl,'oijl_chln');
  else;
    addpath ~/MATLAB/GSW ~/MATLAB/GSW/html ~/MATLAB/GSW/thermodynamics_from_t ~/MATLAB/GSW/pdf ~/MATLAB/GSW/library
  end
  

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% read in subsurface irradiance arrays. For the model, this is the irradiance within the first ocean layer, which means is has been impacted by phytoplanton
%%% through absorption + scattering. And equivalent first layer should be used by observations for comparison (i.e., not irradiance from MODIS, which would be just 
%%% below the surface of the ocean and not impacted by absorption + scattering). 
%%% observations currently from...




dir_rad_sf = obioS.Ed;  % direct radiation
dif_rad_sf = obioS.Es; % diffuse radiation
rad_sf = dir_rad_sf + dif_rad_sf;
cosz = obioS.cosz;

%%% extract acdom %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%5
if use_acdom_MODIS == 1;

acdom450 = obioS.acdom450;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% pull vertical layer spacing information from model

if contains(path_chl,'obio') == 1 
  zoc = obioS.zoc;
  kdm = length(zoc);
end
lato = obioS.lato;
lono = obioS.lono;


npst = 3;
npnd = 17;





if use_pfun == 1;

  tot_chl = obioS.tot_chl;
  obio_P = obioS.obio_P;
else
  if contains(path_chl,'obio') == 1;

    tot_chl = obioS.tot_chl;

  else;
    tot_chl = obioS.tot_chl;
    zoc = obioS.zoc;
    kdm = length(zoc);
  end % if using model
end % if use_pfun == 0





if use_ndet == 1
  ndet = obioS.ndet
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% assign fixed fractions of Ed/Es in each spectral channel

fEd = obioS.fEd;
fEs = obioS.fEs;
lam  = obioS.lam;

%% read in chl-specific IOPs from obio_main_opt.m

path_acbc = path_IOPs;
if use_pfun == 1
  ac = zeros(nchl,length(lam)); % total scattering by phytoplaniton
  bc = zeros(nchl,length(lam)); % total scattering
  bbc = zeros(nchl); % total backscattering
end
aw = zeros(length(lam),1);
bw = zeros(length(lam),1);

bbw = 0.5;

Dmax = 500;
solz = acosd(cosz); % solar zenith angle in degrees; to be replaced with model value
%CDOM absorption exponent
rlam450 = 450.0;
Sdom = 0.014;



tmp = path_acbc;

fid = fopen(path_abw);
tline_w = fgetl(fid);

tlines_w = cell(0,1);

while ischar(tline_w);
  tlines_w{end+1,1} = tline_w;
  tline_w = fgetl(fid);
end

fclose(fid);


%% assign chl-specific IOPs

for i=1:length(lam);

% diatoms
  ac(1,i) = tmp(i,1);
  bc(1,i) = tmp(i,2);
  tmpw = char(tlines_w(i+6));
  aw(i) = str2num(tmpw(15:20));
  bw(i) = str2num(tmpw(25:30));
% chlorophytes
  ac(2,i) = tmp(i+length(lam),1);
  bc(2,i) = tmp(i+length(lam),2);

% cyanobacteria
  ac(3,i) = tmp(i+2*length(lam),1);
  bc(3,i) = tmp(i+2*length(lam),2);

% coccolithpohres

  ac(4,i) = tmp(i+3*length(lam),1);
  bc(4,i) = tmp(i+3*length(lam),2);

end 

if use_pfun ~= 1;
%  load(path_IOPs);
%% load depth-dependent arrays
  ac_chl = ac_chl(imin:imax,jmin:jmax,:,:);
  ac_chl = squeeze(nanmean(ac_chl,[1,2]));
  bc_chl = bc_chl(imin:imax,jmin:jmax,:,:);
  bc_chl = squeeze(nanmean(bc_chl,[1,2]));
  bbc_chl = bbc_chl(imin:imax,jmin:jmax,:,:);
  bbc_chl = squeeze(nanmean(bbc_chl,[1,2]));

% interpolate onto observational depths
ac_chl_int = zeros(length(zoc),length(lam));
bc_chl_int = zeros(length(zoc),length(lam));
bbc_chl_int = zeros(length(zoc),length(lam));
  for i = 1:length(lam);
    ac_chl_int(:,i) = interp1(zoc_IOP,squeeze(ac_chl(:,i)),zoc,'linear','extrap');
    bc_chl_int(:,i) = interp1(zoc_IOP,squeeze(bc_chl(:,i)),zoc,'linear','extrap');
    bbc_chl_int(:,i) = interp1(zoc_IOP,squeeze(bbc_chl(:,i)),zoc,'linear','extrap');
  end
ac_chl = ac_chl_int;
bc_chl = bc_chl_int;
bbc_chl = bbc_chl_int;
end

excdom = zeros(length(lam),1);
for nl = 1:length(lam);
if (lam(nl) == 450);
  nl450 = nl;
end
  rlam = lam(nl);
  excdom(nl) = exp(-Sdom*(rlam-rlam450));
end

%  Compute acdom
acdom = zeros(length(zoc),length(lam));
if use_acdom_MODIS == 0;
for k = 1:kdm;
  actot450 = 0.0;
  atot450  = 0.0;
%% uncomment if you want to use chl to compute acdom
if use_pfun == 1;
  for nt = 1:nchl
    actot450 = actot450  + obio_P(k,nt)*ac(nt,nl450);
  end
else
    actot450 = actot450 + tot_chl(k)*ac_chl(k,nl450);
end
  atot450 = aw(nl450) + actot450;
for nl = npst:npnd
  acdom(k,nl) = 0.2*atot450*excdom(nl);

end
end

else

for k = 1:kdm; 
for nl = npst:npnd
%% uncomment if you want to use acdom from MODIS-AQUA
   if use_ndet == 0;
     acdom(k,nl) = (tot_chl(k)/tot_chl(1))*acdom450*excdom(nl);
   else
     acdom(k,nl) = (ndet(k)/ndet(1))*acdom450*excdom(nl);
   end
end 
end 
end

%% backscatter ratio taken directly form bio_edeu

bbc = [0.002;0.00071;0.0032;0.00071];

% save chl-specific absorption and backscattering from model

if save_IOPs_chl == 1;
  ac_chl = zeros(length(lono),length(lato),kdm,length(lam));
  bc_chl = zeros(length(lono),length(lato),kdm,length(lam));
  bbc_chl = zeros(length(lono),length(lato),kdm,length(lam));
  for i=1:length(lono);
    for j=1:length(lato);
      for k=1:kdm
        for nl=1:length(lam);
          for nt=1:nchl;
            ac_chl(i,j,k,nl) = ac_chl(i,j,k,nl) + ac(nt,nl)*obio_P3d(i,j,k,nt);
            bc_chl(i,j,k,nl) = bc_chl(i,j,k,nl) + bc(nt,nl)*obio_P3d(i,j,k,nt);
            bbc_chl(i,j,k,nl) = bbc_chl(i,j,k,nl) + bbc(nt)*bc(nt,nl)*obio_P3d(i,j,k,nt);
          end
          ac_chl(i,j,k,nl) = ac_chl(i,j,k,nl)/tot_chl_3d(i,j,k);
          bc_chl(i,j,k,nl) = bc_chl(i,j,k,nl)./tot_chl_3d(i,j,k);
          bbc_chl(i,j,k,nl) = bbc_chl(i,j,k,nl)./tot_chl_3d(i,j,k);
        end
      end
    end
  end


%5 save 4d array to mat file
  lat_IOP = lato;
  lon_IOP = lono;
  zoc_IOP = zoc;

  save(strcat('IOP_profiles_chlnorm/',obioS.savenameIOPs),'ac_chl','bc_chl','bbc_chl','lat_IOP','lon_IOP','zoc_IOP');
end
%  conversion from W/m2 to uE/m2/s for each wavelength
planck = 6.6256E-34;   %Plancks constant J sec
c = 2.998E8;      %speed of light m/sec
hc = 1.0/(planck*c);
oavo = 1.0/6.023E23;   % 1/Avogadros number
hcoavo = hc*oavo;
for nl = npst:npnd;
  rlamm = lam(nl)*1.0E-9; %lambda in m
  WtoQ(nl) = rlamm*hcoavo;       %Watts to quanta conversion
end

Edtop = zeros(length(lam),1);
Estop = zeros(length(lam),1);
Kdsf = zeros(length(lam),1);
Kdsf_em2d = zeros(length(lam),1);
Edz = zeros(length(lam),length(zoc));
Esz = zeros(length(lam),length(zoc));
Euz = zeros(length(lam),length(zoc));
%% code from obio_edeu.f in modelE
parsf = 0;
parsf_em2d = 0;
Kd = zeros(length(lam),length(zoc));
Kd_em2d = zeros(length(lam),length(zoc));
par = zeros(length(zoc),1);
par_em2d = zeros(length(zoc),1);
fEdpartot = 0;
fEspartot = 0;



for nl = npst:npnd;
  Edtop(nl) = dir_rad_sf*fEd(nl);
  Estop(nl) = dif_rad_sf*fEs(nl);
  Kdsf(nl) = Edtop(nl)+Estop(nl);     % in W/m2


  Kdsf_em2d(nl) = Kdsf(nl)*lam(nl)*(0.836E-2)*(3600)*(24)*(1E-6);  %in Einstein/(m2 day)

  parsf = parsf + Kdsf(nl);   %in W/m2
  parsf_em2d = parsf_em2d + Kdsf_em2d(nl);   %in Einstein/m2/d



end
for k = 1:kdm-1;
  if k==1
  dz1d = ((zoc(k+1)+zoc(k)))/2;
  else
  dz1d = ((zoc(k+1)) - (zoc(k-1)))/2;
  end
  zd = min(Dmax,dz1d);  
  zirrq = 0.0;
  for nl = npst:npnd;
    Edz(nl,k) = 0.0;
    Esz(nl,k) = 0.0;
    Euz(nl,k) = 0.0;
    actot  = 0.0;
    bctot  = 0.0;
    bbctot = 0.0;
    if use_pfun == 1;
      for ntr = 1:nchl;
        actot  = actot  + obio_P(k,ntr)*ac(ntr,nl);
        bctot  = bctot  + obio_P(k,ntr)*bc(ntr,nl);
        bbctot = bbctot + obio_P(k,ntr)*bbc(ntr)*bc(ntr,nl);
      end
    else
      if acbc_ntr>0;
        actot  = actot  + tot_chl(k)*ac(acbc_ntr,nl);
        bctot  = bctot  + tot_chl(k)*bc(acbc_ntr,nl);
        bbctot = bbctot + tot_chl(k)*bbc(acbc_ntr)*bc(acbc_ntr,nl);
      else;
        actot  = actot  + tot_chl(k)*ac_chl(k,nl);
        bctot  = bctot  + tot_chl(k)*bc_chl(k,nl);
        bbctot = bbctot + tot_chl(k)*bbc_chl(k,nl);
      end
    end
    if exist('chg_sct','var')
      bctot = bctot.*chg_sct;
      bbctot = bbctot.*chg_sct;
    end
    a = aw(nl) + acdom(k,nl) + actot;
    bt = bw(nl) + bctot;
    bb = bbw*bw(nl) + bbctot;
    bb = max(bb,0.0002);

    [Edztmp,Esztmp,Euztmp] = radmod(zd,Edtop(nl),Estop(nl),solz,a,bt,bb,Dmax);
    Edz(nl,k) = Edztmp;
    Esz(nl,k) = Esztmp;
    Euz(nl,k) = Euztmp;
    Edtop(nl) = Edz(nl,k);
    Estop(nl) = Esz(nl,k);

    if (dz1d<=zd);
      Kd(nl,k) = Edz(nl,k)+Esz(nl,k)+Euz(nl,k);    %in W/m2
      Kd_em2d(nl,k) = Kd(nl,k)*lam(nl)*(0.836E-2)*(3600)*(24)*(1E-6);  %in Einstein/(m2 day)
      par(k) = par(k) + Kd(nl,k);   %in W/m2
      par_em2d(k) = par_em2d(k) + Kd_em2d(nl,k);   %in Einstein/m2/d

    end
    end   %nl
  Ebotq = zirrq;
end
 acdomprof = acdom(:,nl450);
if use_pfun == 1;
  actotall = 0;
  acdomall = 0;
  actotlam = 0;
  atot = 0;
else
  actotall = sum(tot_chl.*ac_chl,2);
  actotlam = ac_chl.*tot_chl;
  atot = repmat(aw',[length(zoc),1]) + actotlam + acdom;
  acdomall = sum(acdom,2);
end
PAR = par_em2d;
chl = tot_chl;
depth = zoc;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Edz,Esz,Euz] = radmod(zd,Edtop,Estop,solz,a,bt,bb,Dmax);
 
%  Model of irradiance in the water column.  Accounts for three 
%  irradiance streams:
%
%  Edz = direct downwelling irradiance
%  Esz = diffuse downwelling irradiance
%  Euz = diffuse upwelling irradiance
%
%  solz: solar zenith angle in dgrees
%  Uses Ackelson's (1994, JGR) mod's to the Aas (1987, AO) 
%  two-stream model.
%
%  Propagation is done in energy units, tests are done in quanta,
%  final is quanta for phytoplankton growth.
%
%  Commented out terms produce a max error of 
%  0.8% in Esz for a > 0.004 and bb > 0.0001 and
%  3.9% in Euz for a > 0.004 and bb > 0.00063
 


% average cosine

  rad = 180/pi;
  rsza = solz/rad;
  rn = 1.341;  % index of refraction of pure seawater
  sinszaw = sin(rsza)/rn;
  szaw = asin(sinszaw);
  rmudl = 1.0/cos(szaw);  %avg cosine direct (1 over)
  rmud = min(rmudl,1.5);
  rmud = max(rmud,0.0);

  rmus = 1.0/0.83;      %avg cosine diffuse down

  rnn = 1.341;
  rmuu = 1.0/0.4;             %avg cosine diffuse up
  rbot = 0.0;                 %bottom reflectance
  rd = 1.5;   %these are taken from Ackleson, et al. 1994 (JGR)
  ru = 3.0;
 
%  Downwelling irradiance: Edz, Esz
%  Compute irradiance components at depth
  cd = (a+bt)*rmud;
  Edz = Edtop*exp(-cd*zd);
  if (Edz>1e+10);
    error('Edz > 1e+10');
  end
  au = a*rmuu;
  Bu = ru*bb*rmuu;
  Cu = au+Bu;
  as = a*rmus;
  Bs = rd*bb*rmus;
  Cs = as+Bs;
  Bd = bb*rmud;
  Fd = (bt-bb)*rmud;
  bquad = Cs - Cu;
  cquad = Bs*Bu - Cs*Cu;
  sqarg = max(0.,bquad*bquad - 4.0*cquad);
  a1 = 0.5*(-bquad + sqrt(sqarg));
  a2 = 0.5*(-bquad - sqrt(sqarg));
  S = -(Bu*Bd + Cu*Fd);
  SEdz = S*Edz;
  a2ma1 = a2 - a1;
  rM = SEdz/(a1*a2ma1);
  rN = SEdz/(a2*a2ma1);

  c2 = Estop - rM + rN;


  Ta2z = exp(a2*zd);


  Esz = c2*Ta2z + rM - rN;
  Esz = max(Esz,0.0);




  Eutmp = ((a2+Cs)*c2)*Ta2z + Cs*rM - Cs*rN - Fd*Edz;
  Euz = Eutmp/Bu;
  Euz = max(Euz,0.0);
 
end

