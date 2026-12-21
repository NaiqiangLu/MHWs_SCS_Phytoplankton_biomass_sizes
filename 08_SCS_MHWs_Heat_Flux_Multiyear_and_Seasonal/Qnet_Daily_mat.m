% ERA5 热通量分量及单日净热通量
clc,clear,close all;
file_slhf='SLHF2009_daily.nc';
file_slhfin=ncinfo (file_slhf);
SLHF=ncread(file_slhf,'slhf');
SLHF= SLHF(:,:,215);

SLHF=SLHF./3600; % 将小时累积量换算为 W m^-2

file_sshf='SSHF2009_daily.nc';
file_sshfin=ncinfo (file_sshf);
SSHF=ncread(file_sshf,'sshf');
SSHF= SSHF(:,:,215);

SSHF=SSHF./3600;

file_str='STR2009_daily.nc';
file_strin=ncinfo (file_str);
STR=ncread(file_str,'str');
STR= STR(:,:,215);

STR=STR./3600;

file_ssr='SSR2009_daily.nc';
file_ssrin=ncinfo (file_ssr);
SSR=ncread(file_ssr,'ssr');
SSR= SSR(:,:,215);

SSR=SSR./3600;

Qnet=SSR+SLHF+STR+SSHF;

%% 逐年读取热通量分量并插值至 0.25° 网格
clc; clear; close all;

data_path = 'G:\第二篇\1998-2024月(daily)平均热通量和降水';
years = 1998:2024;

load sst_Lon_Lat
x2 = find(Lon>=100 & Lon<=125);
y2 = find(Lat>=0   & Lat<=25);
Lon = Lon(x2);
Lat = Lat(y2);

[Lon_025, Lat_025] = meshgrid(Lon, Lat);

SSR  = [];
STR  = [];
SLHF = [];
SSHF = [];

for yr = years

    disp(['Processing year: ', num2str(yr)]);

    file_ssr  = fullfile(data_path, ['SSR',  num2str(yr), '_daily.nc']);
    file_str  = fullfile(data_path, ['STR',  num2str(yr), '_daily.nc']);
    file_slhf = fullfile(data_path, ['SLHF', num2str(yr), '_daily.nc']);
    file_sshf = fullfile(data_path, ['SSHF', num2str(yr), '_daily.nc']);

    ssr  = ncread(file_ssr,  'ssr');
    str  = ncread(file_str,  'str');
    slhf = ncread(file_slhf, 'slhf');
    sshf = ncread(file_sshf, 'sshf');

    if yr == years(1)
        lat01 = ncread(file_ssr, 'latitude');
        lon01 = ncread(file_ssr, 'longitude');

        x1 = find(lon01>=100 & lon01<=125);
        y1 = find(lat01>=0   & lat01<=25);

        lon01 = lon01(x1);
        lat01 = lat01(y1);

        [Lon_021, Lat_021] = meshgrid(lon01, lat01);
    end

    ssr  = ssr(x1,y1,:);
    str  = str(x1,y1,:);
    slhf = slhf(x1,y1,:);
    sshf = sshf(x1,y1,:);

    ssr  = ssr  / 3600;
    str  = str  / 3600;
    slhf = slhf / 3600;
    sshf = sshf / 3600;

    ssr  = single(ssr);
    str  = single(str);
    slhf = single(slhf);
    sshf = single(sshf);

    nt = size(ssr,3);
    ssr_i  = nan(length(Lat), length(Lon), nt, 'single');
    str_i  = nan(length(Lat), length(Lon), nt, 'single');
    slhf_i = nan(length(Lat), length(Lon), nt, 'single');
    sshf_i = nan(length(Lat), length(Lon), nt, 'single');

    for t = 1:nt

        ssr_i(:,:,t)  = interp2(Lon_021, Lat_021, ssr(:,:,t)',  Lon_025, Lat_025, 'linear');
        str_i(:,:,t)  = interp2(Lon_021, Lat_021, str(:,:,t)',  Lon_025, Lat_025, 'linear');
        slhf_i(:,:,t) = interp2(Lon_021, Lat_021, slhf(:,:,t)', Lon_025, Lat_025, 'linear');
        sshf_i(:,:,t) = interp2(Lon_021, Lat_021, sshf(:,:,t)', Lon_025, Lat_025, 'linear');

    end

    SSR  = cat(3, SSR,  ssr_i);
    STR  = cat(3, STR,  str_i);
    SLHF = cat(3, SLHF, slhf_i);
    SSHF = cat(3, SSHF, sshf_i);

end

Qnet = SSR + STR + SLHF + SSHF;

Lon = single(Lon);
Lat = single(Lat);

disp(size(Qnet))

save('Qnet_interp025_1998_2024.mat', ...
    'Qnet','SSR','STR','SLHF','SSHF','Lon','Lat','-v7.3');

disp('✅ 拼接 + 插值 + 统一网格 已完成');

%% 净热通量分布
clc,clear;close all;
load Qnet_interp025_1998_2024.mat

Qnetx=Qnet(:,:,225);

figure('pos',[100 100 900 800]);
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,Qnetx,50,'linestyle','none');
shading interp;

hold on;
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.7,0.7,0.7]);
m_grid('linestyle','none','box','on','linewidth',1,'fontsize',18);

hold on;
colormap(m_colmap('diverging',14));
cb=colorbar('southoutside');
caxis([-50  200]);
set(cb,'tickdir','in');
set(cb,'linewidth',1,'fontsize',18,'edgecolor','k','FontName','Times New Roman');
set(get(cb,'ylabel'),'string','Qnet(W m^{-2})','FontSize',26,'FontName','Times New Roman','FontWeight','bold');

SLHF1=SLHF(:,:,225);
SSHF1=SSHF(:,:,225);
SSR1=SSR(:,:,225);
STR1=STR(:,:,225);
