%%%%%%%%%%%%%%%%%%%%%%%%5
% Plot phytplanton absrotpion and scattering coefficeints from MODIS
% and from MODEL-E
% Paul Lerner
% 03/02/2022
%%%%%%%%%%%%%%%%%%%%%%%%%%

clear all
close all
clc

runID = 'E21obio12_wPARfx';
dirnm = 'v2_2';
yravg = '2162-2171'
wkdir = pwd;

save_file_dir = 'IOP_nc_files';
% paths to MODIS data

path_chl = [wkdir,'/MODIS_AQUA/Chlorophyll_a/'];
path_aph443 = [wkdir,'/MODIS_AQUA/aphyto_443/'];
path_bbp443 = [wkdir,'/MODIS_AQUA/bb_particulate/'];


%MODIS-AQUA Seasonal Absorption Data
aph_443_JJA=ncread([path_aph443,'A20021722020264.L3m_SCSU_IOP_aph_443_giop_9km.nc'],'aph_443_giop');
chl_a_modis_JJA=ncread([path_chl,'A20021722020264.L3m_SCSU_CHL_chlor_a_9km.nc'],'chlor_a');
aph_443_JJA = aph_443_JJA;

aph_443_SON=ncread([path_aph443,'A20022642020355.L3m_SCAU_IOP_aph_443_giop_9km.nc'],'aph_443_giop');
chl_a_modis_SON=ncread([path_chl,'A20022642020355.L3m_SCAU_CHL_chlor_a_9km.nc'],'chlor_a');
aph_443_SON = aph_443_SON;


aph_443_DJF=ncread([path_aph443,'A20023552021079.L3m_SCWI_IOP_aph_443_giop_9km.nc'],'aph_443_giop');
chl_a_modis_DJF=ncread([path_chl,'A20023552021079.L3m_SCWI_CHL_chlor_a_9km.nc'],'chlor_a');
aph_443_DJF = aph_443_DJF;


aph_443_MAM=ncread([path_aph443,'A20030802021171.L3m_SCSP_IOP_aph_443_giop_9km.nc'],'aph_443_giop');
chl_a_modis_MAM=ncread([path_chl,'A20030802021171.L3m_SCSP_CHL_chlor_a_9km.nc'],'chlor_a');
aph_443_MAM = aph_443_MAM;

lat_modis_MAM=ncread([path_aph443,'A20030802021171.L3m_SCSP_IOP_aph_443_giop_9km.nc'],'lat');
lon_modis_MAM=ncread([path_aph443,'A20030802021171.L3m_SCSP_IOP_aph_443_giop_9km.nc'],'lon');

[Lat_Modis,Lon_Modis]=meshgrid(lat_modis_MAM,lon_modis_MAM);%Meshgrid for Lat/Lon

Lat_MODIS=Lat_Modis(:);%Unroll Latitudes
Lon_MODIS=Lon_Modis(:);%Unroll Longitude
%%%%%%%%%%%%%%%

% load model data
latmodel = ncread([wkdir,'/modelE_grid/omask.nc'],'lato');
lonmodel = ncread([wkdir,'/modelE_grid/omask.nc'],'lono');
omask = ncread([wkdir,'/modelE_grid/omask.nc'],'oij_mask');

path_chl_mod = [wkdir,'/selected_modelE_arrays_',dirnm,'/oij_tchl/']
path_aph443_mod = [wkdir,'/selected_modelE_arrays_',dirnm,'/l450aph/']
path_bbp443_mod = [wkdir,'/selected_modelE_arrays_',dirnm,'/l450bph/']


M=ncread([path_chl_mod,'MAM',yravg,'.oij_tchl',runID,'.nc'],'oij_tchl');
M=M;
chl_mod_MAM_avg = M';
M=ncread([path_aph443_mod,'MAM',yravg,'.l450aph',runID,'.nc'],'l450aph');
M=squeeze(M(:,:,1))';
a_450_mod_MAM_avg = M;

aph_chl_MAM_450= a_450_mod_MAM_avg;
aph_chl_MAM_450(find(aph_chl_MAM_450 == 0)) = NaN;


%% Spring

% interpolate data to model grid

[LAT_modis,LON_modis] = meshgrid(lat_modis_MAM,lon_modis_MAM);[LAT_model,LON_model] = meshgrid(latmodel,lonmodel); 
lat_nonan = double(LAT_modis(:)); % interpolation is only allowed on double precision arrays 
lon_nonan = double(LON_modis(:)); 
var = aph_443_MAM;
var_nonan = var(:); % need to unpack array 
lat_nonan = lat_nonan(~isnan(var_nonan)); %remove lat elements associated with NaNs in var 
lon_nonan = lon_nonan(~isnan(var_nonan));%remove lon elements associated with NaNs in var 
var_nonan = var_nonan(~isnan(var_nonan)); %remove NaNs in var
F = scatteredInterpolant(lat_nonan,lon_nonan,var_nonan,'linear','none');
varint = F(double(LAT_model),double(LON_model));
mask = omask;
varint(find(mask==0)) = NaN;
varint=varint';

a_450_MAM_diff = aph_chl_MAM_450 - varint;

cd(save_file_dir)
ncid=netcdf.create('MAM_aph443_modis_ongiss.nc','CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'aph_443','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate('MAM_aph443_modis_ongiss.nc','lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate('MAM_aph443_modis_ongiss.nc','lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite('MAM_aph443_modis_ongiss.nc','aph_443',varint');
ncwrite('MAM_aph443_modis_ongiss.nc','lon',lonmodel);
ncwrite('MAM_aph443_modis_ongiss.nc','lat',latmodel);

ncid=netcdf.create(['MAM_aph443_',runID,'.nc'],'CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'aph_450','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate(['MAM_aph443_',runID,'.nc'],'lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate(['MAM_aph443_',runID,'.nc'],'lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite(['MAM_aph443_',runID,'.nc'],'aph_450',aph_chl_MAM_450');
ncwrite(['MAM_aph443_',runID,'.nc'],'lon',lonmodel);
ncwrite(['MAM_aph443_',runID,'.nc'],'lat',latmodel);
cd(wkdir)



figure(13);
cmap=pcolor(lonmodel,latmodel,a_450_MAM_diff)
cmap.EdgeAlpha=0
map = brewermap(16,'RdBu');
map=flipud(map);
colormap(map)
colorbar
caxis([-.02 .02])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll Absorption 450nm Spring Difference (m^-1)');
cd('modis_figs');
saveas(figure(13),['a_450_MAM_Diff_nonorm_',runID,'.png'])
cd ..
close(figure(13));

figure(10);
map=pcolor(lon_modis_MAM,lat_modis_MAM,aph_443_MAM')
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.001 .1])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll Absorption 443nm Spring MODIS (m^-1)')
cd('modis_figs');
saveas(figure(10),['aph_443_MAM_Modis_nonorm_',runID,'.png'])
cd ..
close(figure(10));

figure(7);
map=pcolor(lonmodel,latmodel,aph_chl_MAM_450)
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.001 .11])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorphyll Absorption (450nm) Spring 2801-2810 Model (m^-1)');
cd('modis_figs');
saveas(figure(7),['aphy_450_MAM_Model_nonorm_',runID,'.png'])
cd ..
close(figure(7))

cd(wkdir);

%% Summer

% interpolate data to model grid

M=ncread([path_chl_mod,'JJA',yravg,'.oij_tchl',runID,'.nc'],'oij_tchl');
M=M;
chl_mod_JJA_avg = M';
M=ncread([path_aph443_mod,'JJA',yravg,'.l450aph',runID,'.nc'],'l450aph');
M=squeeze(M(:,:,1))';
a_450_mod_JJA_avg = M;

aph_chl_JJA_450= a_450_mod_JJA_avg;
aph_chl_JJA_450(find(aph_chl_JJA_450 == 0)) = NaN;


lat_nonan = double(LAT_modis(:)); % interpolation is only allowed on double precision arrays 
lon_nonan = double(LON_modis(:));
var = aph_443_JJA;
var_nonan = var(:); % need to unpack array 
lat_nonan = lat_nonan(~isnan(var_nonan)); %remove lat elements associated with NaNs in var 
lon_nonan = lon_nonan(~isnan(var_nonan));%remove lon elements associated with NaNs in var 
var_nonan = var_nonan(~isnan(var_nonan)); %remove NaNs in var
F = scatteredInterpolant(lat_nonan,lon_nonan,var_nonan,'linear','none');
varint = F(double(LAT_model),double(LON_model));
mask = omask;
varint(find(mask==0)) = NaN;
varint=varint';

a_450_JJA_diff = aph_chl_JJA_450 - varint;

cd(save_file_dir)
ncid=netcdf.create('JJA_aph443_modis_ongiss.nc','CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'aph_443','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate('JJA_aph443_modis_ongiss.nc','lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate('JJA_aph443_modis_ongiss.nc','lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite('JJA_aph443_modis_ongiss.nc','aph_443',varint');
ncwrite('JJA_aph443_modis_ongiss.nc','lon',lonmodel);
ncwrite('JJA_aph443_modis_ongiss.nc','lat',latmodel);

ncid=netcdf.create(['JJA_aph443_',runID,'.nc'],'CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'aph_450','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate(['JJA_aph443_',runID,'.nc'],'lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate(['JJA_aph443_',runID,'.nc'],'lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite(['JJA_aph443_',runID,'.nc'],'aph_450',aph_chl_JJA_450');
ncwrite(['JJA_aph443_',runID,'.nc'],'lon',lonmodel);
ncwrite(['JJA_aph443_',runID,'.nc'],'lat',latmodel);

cd(wkdir)



figure(13);
cmap=pcolor(lonmodel,latmodel,a_450_JJA_diff)
cmap.EdgeAlpha=0
map = brewermap(16,'RdBu');
map=flipud(map);
colormap(map)
colorbar
caxis([-.02 .02])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll Absorption 450nm Summer Difference (m^-1)');
cd('modis_figs');
saveas(figure(13),['a_450_JJA_Diff_nonorm_',runID,'.png'])
cd ..
close(figure(13));

figure(10);
map=pcolor(lon_modis_MAM,lat_modis_MAM,aph_443_JJA')
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.001 .1])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll Absorption 443nm Summer MODIS (m^-1)')
cd('modis_figs');
saveas(figure(10),['aph_443_JJA_Modis_nonorm_',runID,'.png'])
cd ..
close(figure(10));

figure(7);
map=pcolor(lonmodel,latmodel,aph_chl_JJA_450)
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.001 .1])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorphyll Absorption (450nm) Summer 2801-2810 Model (m^-1)');
cd('modis_figs');
saveas(figure(7),['aphy_450_JJA_Model_nonorm_',runID,'.png'])
cd ..
close(figure(7))

cd(wkdir);


%% Fall

% interpolate data to model grid

M=ncread([path_chl_mod,'SON',yravg,'.oij_tchl',runID,'.nc'],'oij_tchl');
M=M;
chl_mod_SON_avg = M';
M=ncread([path_aph443_mod,'SON',yravg,'.l450aph',runID,'.nc'],'l450aph');
M=squeeze(M(:,:,1))';
a_450_mod_SON_avg = M;

aph_chl_SON_450= a_450_mod_SON_avg;
aph_chl_SON_450(find(aph_chl_SON_450 == 0)) = NaN;


lat_nonan = double(LAT_modis(:)); % interpolation is only allowed on double precision arrays 
lon_nonan = double(LON_modis(:));
var = aph_443_SON;
var_nonan = var(:); % need to unpack array 
lat_nonan = lat_nonan(~isnan(var_nonan)); %remove lat elements associated with NaNs in var 
lon_nonan = lon_nonan(~isnan(var_nonan));%remove lon elements associated with NaNs in var 
var_nonan = var_nonan(~isnan(var_nonan)); %remove NaNs in var
F = scatteredInterpolant(lat_nonan,lon_nonan,var_nonan,'linear','none');
varint = F(double(LAT_model),double(LON_model));
mask = omask;
varint(find(mask==0)) = NaN;
varint=varint';

a_450_SON_diff = aph_chl_SON_450 - varint;
cd(save_file_dir)

ncid=netcdf.create('SON_aph443_modis_ongiss.nc','CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'aph_443','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate('SON_aph443_modis_ongiss.nc','lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate('SON_aph443_modis_ongiss.nc','lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite('SON_aph443_modis_ongiss.nc','aph_443',varint');
ncwrite('SON_aph443_modis_ongiss.nc','lon',lonmodel);
ncwrite('SON_aph443_modis_ongiss.nc','lat',latmodel);

ncid=netcdf.create(['SON_aph443_',runID,'.nc'],'CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'aph_450','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate(['SON_aph443_',runID,'.nc'],'lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate(['SON_aph443_',runID,'.nc'],'lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite(['SON_aph443_',runID,'.nc'],'aph_450',aph_chl_JJA_450');
ncwrite(['SON_aph443_',runID,'.nc'],'lon',lonmodel);
ncwrite(['SON_aph443_',runID,'.nc'],'lat',latmodel);
cd(wkdir)


figure(13);
cmap=pcolor(lonmodel,latmodel,a_450_SON_diff)
cmap.EdgeAlpha=0
map = brewermap(16,'RdBu');
map=flipud(map);
colormap(map)
colorbar
caxis([-.02 .02])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll Absorption 450nm Fall Difference (m^-1)');
cd('modis_figs');
saveas(figure(13),['a_450_SON_Diff_nonorm_',runID,'.png'])
cd ..
close(figure(13));

figure(10);
map=pcolor(lon_modis_MAM,lat_modis_MAM,aph_443_SON')
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.001 .1])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll Absorption 443nm Fall MODIS (m^-1)')
cd('modis_figs');
saveas(figure(10),['aph_443_SON_Modis_nonorm_',runID,'.png'])
cd ..
close(figure(10));

figure(7);
map=pcolor(lonmodel,latmodel,aph_chl_SON_450)
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.001 .1])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorphyll Absorption (450nm) Fall 2801-2810 Model (m^-1)');
cd('modis_figs');
saveas(figure(7),['aphy_450_SON_Model_nonorm_',runID,'.png'])
cd ..
close(figure(7))

%% Winter

% interpolate data to model grid

M=ncread([path_chl_mod,'DJF',yravg,'.oij_tchl',runID,'.nc'],'oij_tchl');
M=M;
chl_mod_DJF_avg = M';
M=ncread([path_aph443_mod,'DJF',yravg,'.l450aph',runID,'.nc'],'l450aph');
M=squeeze(M(:,:,1))';
a_450_mod_DJF_avg = M;

aph_chl_DJF_450= a_450_mod_DJF_avg;
aph_chl_DJF_450(find(aph_chl_DJF_450 == 0)) = NaN;

lat_nonan = double(LAT_modis(:)); % interpolation is only allowed on double precision arrays 
lon_nonan = double(LON_modis(:));
var = aph_443_DJF;
var_nonan = var(:); % need to unpack array 
lat_nonan = lat_nonan(~isnan(var_nonan)); %remove lat elements associated with NaNs in var 
lon_nonan = lon_nonan(~isnan(var_nonan));%remove lon elements associated with NaNs in var 
var_nonan = var_nonan(~isnan(var_nonan)); %remove NaNs in var
F = scatteredInterpolant(lat_nonan,lon_nonan,var_nonan,'linear','none');
varint = F(double(LAT_model),double(LON_model));
mask = omask;
varint(find(mask==0)) = NaN;
varint=varint';

a_450_DJF_diff = aph_chl_DJF_450 - varint;

cd(save_file_dir)

ncid=netcdf.create('DJF_aph443_modis_ongiss.nc','CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'aph_443','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate('DJF_aph443_modis_ongiss.nc','lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate('DJF_aph443_modis_ongiss.nc','lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite('DJF_aph443_modis_ongiss.nc','aph_443',varint');
ncwrite('DJF_aph443_modis_ongiss.nc','lon',lonmodel);
ncwrite('DJF_aph443_modis_ongiss.nc','lat',latmodel);

ncid=netcdf.create(['DJF_aph443_',runID,'.nc'],'CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'aph_450','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate(['DJF_aph443_',runID,'.nc'],'lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate(['DJF_aph443_',runID,'.nc'],'lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite(['DJF_aph443_',runID,'.nc'],'aph_450',aph_chl_DJF_450');
ncwrite(['DJF_aph443_',runID,'.nc'],'lon',lonmodel);
ncwrite(['DJF_aph443_',runID,'.nc'],'lat',latmodel);
cd(wkdir)



figure(13);
cmap=pcolor(lonmodel,latmodel,a_450_DJF_diff)
cmap.EdgeAlpha=0
map = brewermap(16,'RdBu');
map=flipud(map);
colormap(map)
colorbar
caxis([-.02 .02])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll Absorption 450nm Winter Difference (m^-1)');
cd('modis_figs');
saveas(figure(13),['a_450_DJF_Diff_nonorm_',runID,'.png'])
cd ..
close(figure(13));

figure(10);
map=pcolor(lon_modis_MAM,lat_modis_MAM,aph_443_DJF')
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.001 .1])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll Absorption 443nm Winter MODIS (m^-1)')
cd('modis_figs');
saveas(figure(10),['aph_443_DJF_Modis_nonorm_',runID,'.png'])
cd ../
close(figure(10));

figure(7);
map=pcolor(lonmodel,latmodel,aph_chl_DJF_450)
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.001 .1])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorphyll Absorption (450nm) Winter 2801-2810 Model (m^-1)');
cd('modis_figs');
saveas(figure(7),['aphy_450_DJF_Model_nonorm_',runID,'.png'])
cd ..
close(figure(7))


cd(wkdir);


%%%%%%%%%%% Backscatter plots %%%%%%%%%%%%%%%%%%%%%

%MODIS-AQUA Seasonal Backscatter Data
bph_443_JJA=ncread([path_bbp443,'A20021722020264.L3m_SCSU_IOP_bbp_443_giop_9km.nc'],'bbp_443_giop');
bph_443_JJA = bph_443_JJA;

bph_443_SON=ncread([path_bbp443,'A20022642020355.L3m_SCAU_IOP_bbp_443_giop_9km.nc'],'bbp_443_giop');
bph_443_SON = bph_443_SON;


bph_443_DJF=ncread([path_bbp443,'A20023552021079.L3m_SCWI_IOP_bbp_443_giop_9km.nc'],'bbp_443_giop');
bph_443_DJF = bph_443_DJF;


bph_443_MAM=ncread([path_bbp443,'A20030802021171.L3m_SCSP_IOP_bbp_443_giop_9km.nc'],'bbp_443_giop');
bph_443_MAM = bph_443_MAM;

lat_modis_MAM=ncread([path_aph443,'A20030802021171.L3m_SCSP_IOP_aph_443_giop_9km.nc'],'lat');
lon_modis_MAM=ncread([path_aph443,'A20030802021171.L3m_SCSP_IOP_aph_443_giop_9km.nc'],'lon');

[Lat_Modis,Lon_Modis]=meshgrid(lat_modis_MAM,lon_modis_MAM);%Meshgrid for Lat/Lon

Lat_MODIS=Lat_Modis(:);%Unroll Latitudes
Lon_MODIS=Lon_Modis(:);%Unroll Longitude
%%%%%%%%%%%%%%%

% load model data


path_chl_mod = [wkdir,'/selected_modelE_arrays_',dirnm,'/oij_tchl/']
path_bph443_mod = [wkdir,'/selected_modelE_arrays_',dirnm,'/l450bph/']
path_bbp443_mod = [wkdir,'/selected_modelE_arrays_',dirnm,'/l450bph/']


M=ncread([path_chl_mod,'MAM',yravg,'.oij_tchl',runID,'.nc'],'oij_tchl');
M=M;
chl_mod_MAM_avg = M';
M=ncread([path_bph443_mod,'MAM',yravg,'.l450bph',runID,'.nc'],'l450bph');
M=squeeze(M(:,:,1))';
b_450_mod_MAM_avg = M;

bph_chl_MAM_450= b_450_mod_MAM_avg;
bph_chl_MAM_450(find(bph_chl_MAM_450 == 0))  = NaN;

%% Spring

% interpolate data to model grid

[LAT_modis,LON_modis] = meshgrid(lat_modis_MAM,lon_modis_MAM);[LAT_model,LON_model] = meshgrid(latmodel,lonmodel); 
lat_nonan = double(LAT_modis(:)); % interpolation is only allowed on double precision arrays 
lon_nonan = double(LON_modis(:)); 
var = bph_443_MAM;
var_nonan = var(:); % need to unpack array 
lat_nonan = lat_nonan(~isnan(var_nonan)); %remove lat elements associated with NaNs in var 
lon_nonan = lon_nonan(~isnan(var_nonan));%remove lon elements associated with NaNs in var 
var_nonan = var_nonan(~isnan(var_nonan)); %remove NaNs in var
F = scatteredInterpolant(lat_nonan,lon_nonan,var_nonan,'linear','none');
varint = F(double(LAT_model),double(LON_model));
mask = omask;
varint(find(mask==0)) = NaN;
varint=varint';

b_450_MAM_diff = bph_chl_MAM_450 - varint;

cd(save_file_dir)

ncid=netcdf.create('MAM_bph443_modis_ongiss.nc','CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'bph_443','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate('MAM_bph443_modis_ongiss.nc','lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate('MAM_bph443_modis_ongiss.nc','lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite('MAM_bph443_modis_ongiss.nc','bph_443',varint');
ncwrite('MAM_bph443_modis_ongiss.nc','lon',lonmodel);
ncwrite('MAM_bph443_modis_ongiss.nc','lat',latmodel);

ncid=netcdf.create(['MAM_bph443_',runID,'.nc'],'CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'bph_450','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate(['MAM_bph443_',runID,'.nc'],'lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate(['MAM_bph443_',runID,'.nc'],'lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite(['MAM_bph443_',runID,'.nc'],'bph_450',bph_chl_MAM_450');
ncwrite(['MAM_bph443_',runID,'.nc'],'lon',lonmodel);
ncwrite(['MAM_bph443_',runID,'.nc'],'lat',latmodel);

cd(wkdir)


figure(13);
cmap=pcolor(lonmodel,latmodel,b_450_MAM_diff)
cmap.EdgeAlpha=0
map = brewermap(16,'RdBu');
map=flipud(map);
colormap(map)
colorbar
caxis([-.001 .001])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll backscatter 450nm Spring Difference (m2/mg)');
cd('modis_figs');
saveas(figure(13),['b_450_MAM_Diff_nonorm_',runID,'.png'])
cd ..
close(figure(13));

figure(10);
map=pcolor(lon_modis_MAM,lat_modis_MAM,bph_443_MAM')
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.00001 .01])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll backscatter 443nm Spring MODIS (m2/mg)')
cd('modis_figs');
saveas(figure(10),['bph_443_MAM_Modis_nonorm_',runID,'.png'])
cd ..
close(figure(10));

figure(7);
map=pcolor(lonmodel,latmodel,bph_chl_MAM_450)
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.00001 .01])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorphyll backscatter (450nm) Spring 2801-2810 Model (m2/mg)');
cd('modis_figs');
saveas(figure(7),['bphy_450_MAM_Model_nonorm',runID,'.png'])
cd ..
close(figure(7))

cd(wkdir);

%% Summer

% interpolate data to model grid

M=ncread([path_chl_mod,'JJA',yravg,'.oij_tchl',runID,'.nc'],'oij_tchl');
M=M;
chl_mod_JJA_avg = M';
M=ncread([path_bph443_mod,'JJA',yravg,'.l450bph',runID,'.nc'],'l450bph');
M=squeeze(M(:,:,1))';
b_450_mod_JJA_avg = M;

bph_chl_JJA_450= b_450_mod_JJA_avg;
bph_chl_JJA_450(find(bph_chl_JJA_450 == 0))  = NaN;


lat_nonan = double(LAT_modis(:)); % interpolation is only allowed on double precision arrays 
lon_nonan = double(LON_modis(:));
var = bph_443_JJA;
var_nonan = var(:); % need to unpack array 
lat_nonan = lat_nonan(~isnan(var_nonan)); %remove lat elements associated with NaNs in var 
lon_nonan = lon_nonan(~isnan(var_nonan));%remove lon elements associated with NaNs in var 
var_nonan = var_nonan(~isnan(var_nonan)); %remove NaNs in var
F = scatteredInterpolant(lat_nonan,lon_nonan,var_nonan,'linear','none');
varint = F(double(LAT_model),double(LON_model));
mask = omask;
varint(find(mask==0)) = NaN;
varint=varint';

b_450_JJA_diff = bph_chl_JJA_450 - varint;
cd(save_file_dir)

ncid=netcdf.create('JJA_bph443_modis_ongiss.nc','CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'bph_443','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate('JJA_bph443_modis_ongiss.nc','lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate('JJA_bph443_modis_ongiss.nc','lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite('JJA_bph443_modis_ongiss.nc','bph_443',varint');
ncwrite('JJA_bph443_modis_ongiss.nc','lon',lonmodel);
ncwrite('JJA_bph443_modis_ongiss.nc','lat',latmodel);

ncid=netcdf.create(['JJA_bph443_',runID,'.nc'],'CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'bph_450','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate(['JJA_bph443_',runID,'.nc'],'lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate(['JJA_bph443_',runID,'.nc'],'lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite(['JJA_bph443_',runID,'.nc'],'bph_450',bph_chl_JJA_450');
ncwrite(['JJA_bph443_',runID,'.nc'],'lon',lonmodel);
ncwrite(['JJA_bph443_',runID,'.nc'],'lat',latmodel);
cd(wkdir)

figure(13);
cmap=pcolor(lonmodel,latmodel,b_450_JJA_diff)
cmap.EdgeAlpha=0
map = brewermap(16,'RdBu');
map=flipud(map);
colormap(map)
colorbar
caxis([-.001 .001])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll backscatter 450nm Summer Difference (m2/mg)');
cd('modis_figs');
saveas(figure(13),['b_450_JJA_Diff_nonorm_',runID,'.png'])
cd ..
close(figure(13));

figure(10);
map=pcolor(lon_modis_MAM,lat_modis_MAM,bph_443_JJA')
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.00001 .01])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll backscatter 443nm Summer MODIS (m2/mg)')
cd('modis_figs');
saveas(figure(10),['bph_443_JJA_Modis_nonorm_',runID,'.png'])
cd ..
close(figure(10));

figure(7);
map=pcolor(lonmodel,latmodel,bph_chl_JJA_450)
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.00001 .01])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorphyll backscatter (450nm) Summer 2801-2810 Model (m2/mg)');
cd('modis_figs');
saveas(figure(7),['bphy_450_JJA_Model_nonorm_',runID,'.png'])
cd ..
close(figure(7))

cd(wkdir);


%% Fall

% interpolate data to model grid

M=ncread([path_chl_mod,'SON',yravg,'.oij_tchl',runID,'.nc'],'oij_tchl');
M=M;
chl_mod_SON_avg = M';
M=ncread([path_bph443_mod,'SON',yravg,'.l450bph',runID,'.nc'],'l450bph');
M=squeeze(M(:,:,1))';
b_450_mod_SON_avg = M;

bph_chl_SON_450= b_450_mod_SON_avg;
bph_chl_SON_450(find(bph_chl_SON_450 == 0))  = NaN;


lat_nonan = double(LAT_modis(:)); % interpolation is only allowed on double precision arrays 
lon_nonan = double(LON_modis(:));
var = bph_443_SON;
var_nonan = var(:); % need to unpack array 
lat_nonan = lat_nonan(~isnan(var_nonan)); %remove lat elements associated with NaNs in var 
lon_nonan = lon_nonan(~isnan(var_nonan));%remove lon elements associated with NaNs in var 
var_nonan = var_nonan(~isnan(var_nonan)); %remove NaNs in var
F = scatteredInterpolant(lat_nonan,lon_nonan,var_nonan,'linear','none');
varint = F(double(LAT_model),double(LON_model));
mask = omask;
varint(find(mask==0)) = NaN;
varint=varint';

b_450_SON_diff = bph_chl_SON_450 - varint;
cd(save_file_dir)

ncid=netcdf.create('SON_bph443_modis_ongiss.nc','CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'bph_443','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate('SON_bph443_modis_ongiss.nc','lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate('SON_bph443_modis_ongiss.nc','lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite('SON_bph443_modis_ongiss.nc','bph_443',varint');
ncwrite('SON_bph443_modis_ongiss.nc','lon',lonmodel);
ncwrite('SON_bph443_modis_ongiss.nc','lat',latmodel);

ncid=netcdf.create(['SON_bph443_',runID,'.nc'],'CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'bph_450','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate(['SON_bph443_',runID,'.nc'],'lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate(['SON_bph443_',runID,'.nc'],'lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite(['SON_bph443_',runID,'.nc'],'bph_450',bph_chl_SON_450');
ncwrite(['SON_bph443_',runID,'.nc'],'lon',lonmodel);
ncwrite(['SON_bph443_',runID,'.nc'],'lat',latmodel);
cd(wkdir)

figure(13);
cmap=pcolor(lonmodel,latmodel,b_450_SON_diff)
cmap.EdgeAlpha=0
map = brewermap(16,'RdBu');
map=flipud(map);
colormap(map)
colorbar
caxis([-.001 .001])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll backscatter 450nm Fall Difference (m2/mg)');
cd('modis_figs');
saveas(figure(13),['b_450_SON_Diff_nonorm_',runID,'.png'])
cd ..
close(figure(13));

figure(10);
map=pcolor(lon_modis_MAM,lat_modis_MAM,bph_443_SON')
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.00001 .01])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll backscatter 443nm Fall MODIS (m2/mg)')
cd('modis_figs');
saveas(figure(10),['bph_443_SON_Modis_nonorm_',runID,'.png'])
cd ..
close(figure(10));

figure(7);
map=pcolor(lonmodel,latmodel,bph_chl_SON_450)
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.00001 .01])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorphyll backscatter (450nm) Fall 2801-2810 Model (m2/mg)');
cd('modis_figs');
saveas(figure(7),['bphy_450_SON_Model_nonorm_',runID,'.png'])
cd ..
close(figure(7))

%% Winter

% interpolate data to model grid

M=ncread([path_chl_mod,'DJF',yravg,'.oij_tchl',runID,'.nc'],'oij_tchl');
M=M;
chl_mod_DJF_avg = M';
M=ncread([path_bph443_mod,'DJF',yravg,'.l450bph',runID,'.nc'],'l450bph');
M=squeeze(M(:,:,1))';
b_450_mod_DJF_avg = M;

bph_chl_DJF_450= b_450_mod_DJF_avg;
bph_chl_DJF_450(find(bph_chl_DJF_450 == 0))  = NaN;


lat_nonan = double(LAT_modis(:)); % interpolation is only allowed on double precision arrays 
lon_nonan = double(LON_modis(:));
var = bph_443_DJF;
var_nonan = var(:); % need to unpack array 
lat_nonan = lat_nonan(~isnan(var_nonan)); %remove lat elements associated with NaNs in var 
lon_nonan = lon_nonan(~isnan(var_nonan));%remove lon elements associated with NaNs in var 
var_nonan = var_nonan(~isnan(var_nonan)); %remove NaNs in var
F = scatteredInterpolant(lat_nonan,lon_nonan,var_nonan,'linear','none');
varint = F(double(LAT_model),double(LON_model));
mask = omask;
varint(find(mask==0)) = NaN;
varint=varint';

b_450_DJF_diff = bph_chl_DJF_450 - varint;

cd(save_file_dir)

ncid=netcdf.create('DJF_bph443_modis_ongiss.nc','CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'bph_443','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate('DJF_bph443_modis_ongiss.nc','lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate('DJF_bph443_modis_ongiss.nc','lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite('DJF_bph443_modis_ongiss.nc','bph_443',varint');
ncwrite('DJF_bph443_modis_ongiss.nc','lon',lonmodel);
ncwrite('DJF_bph443_modis_ongiss.nc','lat',latmodel);

ncid=netcdf.create(['DJF_bph443_',runID,'.nc'],'CLOBBER'); % fractional O2 saturation in sw
londimid=netcdf.defDim(ncid,'lon',length(lonmodel)); % dimension of model E lon
latdimid=netcdf.defDim(ncid,'lat',length(latmodel)); % dimension of model E lat

varid=netcdf.getConstant('NC_GLOBAL');
netcdf.putAtt(ncid,varid,'creation_date',datestr(now)); % creation date as global attribute
varid=netcdf.defVar(ncid,'bph_450','double',[londimid,latdimid]);
netcdf.putAtt(ncid,varid,'_FillValue', -9999)
netcdf.close(ncid);

% create and write to nc variables


nccreate(['DJF_bph443_',runID,'.nc'],'lon','Dimensions',{'lon',length(lonmodel)},'Format','classic');
nccreate(['DJF_bph443_',runID,'.nc'],'lat','Dimensions',{'lat',length(latmodel)},'Format','classic');

ncwrite(['DJF_bph443_',runID,'.nc'],'bph_450',bph_chl_DJF_450');
ncwrite(['DJF_bph443_',runID,'.nc'],'lon',lonmodel);
ncwrite(['DJF_bph443_',runID,'.nc'],'lat',latmodel);
cd(wkdir)

figure(13);
cmap=pcolor(lonmodel,latmodel,b_450_DJF_diff)
cmap.EdgeAlpha=0
map = brewermap(16,'RdBu');
map=flipud(map);
colormap(map)
colorbar
caxis([-.001 .001])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll backscatter 450nm Winter Difference (m2/mg)');
cd('modis_figs');
saveas(figure(13),['b_450_DJF_Diff_nonorm_',runID,'.png'])
cd ..
close(figure(13));

figure(10);
map=pcolor(lon_modis_MAM,lat_modis_MAM,bph_443_DJF')
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.00001 .01])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorophyll backscatter 443nm Winter MODIS (m2/mg)')
cd('modis_figs');
saveas(figure(10),['bph_443_DJF_Modis_nonorm_',runID,'.png'])
cd ..
close(figure(10));

figure(7);
map=pcolor(lonmodel,latmodel,bph_chl_DJF_450)
map.EdgeAlpha=0
set(gca,'Colorscale','log');
colorbar
caxis([0.00001 .01])
xlabel('longitude (degrees east)')
ylabel('latitude (degrees north)')
title('Chlorphyll backscatter (450nm) Winter 2801-2810 Model (m2/mg)');
cd('modis_figs');
saveas(figure(7),['bphy_450_DJF_Model_nonorm_',runID,'.png'])
cd ..
close(figure(7))


cd(wkdir);



