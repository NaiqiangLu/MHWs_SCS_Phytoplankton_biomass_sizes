%% Copernicus 三个粒级的 Chl-a 浓度
clc,clear;
file='cmems_obs-oc_glo_bgc-plankton_my_l3-multi-4km_P1D_20030101_20030630.nc';
fileinfo=ncinfo(file);
lon=ncread(file,'longitude');
lat=ncread(file,'latitude');
micro=ncread(file,'MICRO');
nano=ncread(file,'NANO');
pico=ncread(file,'PICO');

micro=nanmean(micro(:,:,1:31),3);
nano=nanmean(nano(:,:,1:31),3);
pico=nanmean(pico(:,:,1:31),3);

figure('Position',[100 100 900 350]);

m_proj('mercator','lon',[105 125],'lat',[0 25]);

data_all = {micro, nano, pico};
name_used = {'MICRO','NANO','PICO'};

for i = 1:3
    subplot(1,3,i)

    m_pcolor(lon, lat, data_all{i}');
    shading interp

    m_gshhs_i('patch',[0.7 0.7 0.7]);
    m_grid('linestyle','none','box','on','tickdir','in');

    colormap(m_colmap('jet'));
    colorbar('location','southoutside');
    caxis([0 0.4]);
    title([name_used{i}]);

end

%% 逐日插值至 0.25° 网格，按时间拼接（1998–2024）
clc; clear;close all;

dataDir = 'G:\第二篇\PFTs';
outFile = 'PFTs0.25_1998_2024.mat';

files = dir(fullfile(dataDir,...
'cmems_obs-oc_glo_bgc-plankton_my_l3-multi-4km_P1D_*.nc'));

fnames = sort({files.name});

load sst_Lon_Lat.mat

[Lon025,Lat025] = meshgrid(Lon,Lat);

file0 = fullfile(dataDir,fnames{1});

lon4 = ncread(file0,'longitude');
lat4 = ncread(file0,'latitude');

[Lon4,Lat4] = meshgrid(lon4,lat4);

total_days = 0;

% 按文件统计天数，确定时间维长度。
for i = 1:numel(fnames)

    info = ncinfo(fullfile(dataDir,fnames{i}),'MICRO');
    total_days = total_days + info.Size(3);

end

fprintf('总天数 = %d\n', total_days);

nx = length(Lon);
ny = length(Lat);

MICRO = nan(nx,ny,total_days,'single');
NANO  = nan(nx,ny,total_days,'single');
PICO  = nan(nx,ny,total_days,'single');

t0 = 1;

for i = 1:numel(fnames)

    f = fullfile(dataDir,fnames{i});
    fprintf('Processing %s\n',fnames{i});

    micro = ncread(f,'MICRO');
    nano  = ncread(f,'NANO');
    pico  = ncread(f,'PICO');

    nt = size(micro,3);

    for t = 1:nt

        micro_day = squeeze(micro(:,:,t))';
        nano_day  = squeeze(nano(:,:,t))';
        pico_day  = squeeze(pico(:,:,t))';
        micro_day(micro_day < 0) = nan;
        nano_day(nano_day < 0)  = nan;
        pico_day(pico_day < 0)  = nan;

        MICRO(:,:,t0) = interp2(Lon4,Lat4,micro_day,...
            Lon025,Lat025,'linear');

        NANO(:,:,t0)  = interp2(Lon4,Lat4,nano_day,...
            Lon025,Lat025,'linear');

        PICO(:,:,t0)  = interp2(Lon4,Lat4,pico_day,...
            Lon025,Lat025,'linear');

        t0 = t0 + 1;  % 跨文件连续的日期索引

    end

end

if t0-1 ~= total_days
    error('时间维拼接出错');
end

disp('0.25° PFTs数据生成完成');

save(outFile,...
    'MICRO','NANO','PICO','Lon','Lat','-v7.3');

disp('已保存 PFTs0.25_1998_2024.mat');

%% 插值后的浓度分布
clc,clear;close all;

load PFTs0.25_1998_2024.mat

micro=nanmean(MICRO(:,:,1827:1900),3);
nano=nanmean(NANO(:,:,1827:1900),3);
pico=nanmean(PICO(:,:,1827:1900),3);

figure('Position',[100 100 900 400]);

m_proj('mercator','lon',[100  125],'lat',[0 25]);

data_all = {micro, nano, pico};
name_used = {'MICRO','NANO','PICO'};

for i = 1:3
    subplot(1,3,i)

    m_pcolor(Lon, Lat, data_all{i});
    shading interp

    m_gshhs_i('patch',[0.7 0.7 0.7]);
    m_grid('linestyle','none','box','on','tickdir','in');

    colormap(m_colmap('jet'));
    colorbar('location','southoutside');
    caxis([0 0.35]);
    title([name_used{i}]);

end

%% 各粒级浓度的逐日气候态
clc; clear; close all;
tic
data_path = 'G:\第二篇\PFTs';
load(fullfile(data_path,'PFTs0.25_1998_2024.mat'));

[ni,nj,ndays] = size(MICRO);
fprintf('Data size: %d x %d x %d\n',ni,nj,ndays);

MICRO(MICRO< 0) = NaN;
NANO(NANO< 0) = NaN;
PICO(PICO< 0) = NaN;

dates_all = datetime(1998,1,1):datetime(2024,12,31);

if length(dates_all) ~= ndays
    error('时间长度与数据天数不一致');
end

MICRO_sum = zeros(ni,nj,366);
NANO_sum  = zeros(ni,nj,366);
PICO_sum  = zeros(ni,nj,366);

MICRO_count = zeros(ni,nj,366);
NANO_count  = zeros(ni,nj,366);
PICO_count  = zeros(ni,nj,366);

fprintf('Start accumulating climatology...\n');

for d = 1:ndays

    date_now = dates_all(d);

    y = year(date_now);
    m = month(date_now);

    leap = (mod(y,4)==0 & mod(y,100)~=0) | mod(y,400)==0;

    doy = day(date_now,'dayofyear');

    if ~leap && m>=3  % 平年从 3 月 1 日起，日序后移一天
        doy = doy + 1;
    end

    data = MICRO(:,:,d);
    valid = ~isnan(data);
    tmp = data; tmp(~valid) = 0;
    MICRO_sum(:,:,doy) = MICRO_sum(:,:,doy) + tmp;
    MICRO_count(:,:,doy) = MICRO_count(:,:,doy) + valid;

    data = NANO(:,:,d);
    valid = ~isnan(data);
    tmp = data; tmp(~valid) = 0;
    NANO_sum(:,:,doy) = NANO_sum(:,:,doy) + tmp;
    NANO_count(:,:,doy) = NANO_count(:,:,doy) + valid;

    data = PICO(:,:,d);
    valid = ~isnan(data);
    tmp = data; tmp(~valid) = 0;
    PICO_sum(:,:,doy) = PICO_sum(:,:,doy) + tmp;
    PICO_count(:,:,doy) = PICO_count(:,:,doy) + valid;

    if mod(d,365)==0
        fprintf('Processed %d / %d\n',d,ndays);
    end

end

clim_MICRO = MICRO_sum ./ MICRO_count;
clim_NANO  = NANO_sum  ./ NANO_count;
clim_PICO  = PICO_sum  ./ PICO_count;

clim_MICRO(MICRO_count==0) = NaN;
clim_NANO(NANO_count==0)   = NaN;
clim_PICO(PICO_count==0)   = NaN;

save(fullfile(data_path,'climPFTs.mat'),...
    'clim_MICRO','clim_NANO','clim_PICO','Lon','Lat','-v7.3');

fprintf('PFTs climatology saved to climPFTs.mat\n');
toc

%% 各粒级的气候态分布
clc,clear;close all;

load climPFTs.mat;

micro=clim_MICRO(:,:,61);
nano=clim_NANO(:,:,61);
pico=clim_PICO(:,:,61);

figure('Position',[100 100 900 500]);

m_proj('mercator','lon',[105 125],'lat',[0 25]);

data_all = {micro, nano, pico};
name_used = {'MICRO','NANO','PICO'};

for i = 1:3
    subplot(1,3,i)

    m_pcolor(Lon, Lat, data_all{i});
    shading interp

    m_gshhs_i('patch',[0.7 0.7 0.7]);
    m_grid('linestyle','none','box','on','tickdir','in');

    colormap(m_colmap('jet'));
    colorbar('location','southoutside');
    caxis([0 0.3]);
    title([name_used{i}]);

end

%% 逐日粒径组成
clc,clear;close all
load PFTs0.25_1998_2024.mat

Tphyto = sum(cat(4, MICRO, NANO, PICO), 4, 'omitnan');

Tphyto(Tphyto==0) = NaN;

Fmicro = MICRO ./ Tphyto;
Fnano  = NANO  ./ Tphyto;
Fpico  = PICO  ./ Tphyto;

save('Fphyto1998-2024.mat',"Fpico","Fnano","Fmicro","Lon","Lat");

%% 根据各粒级浓度的气候态计算比例
clc,clear,close all
load climPFTs.mat

Tclim = sum(cat(4, clim_MICRO, clim_NANO, clim_PICO), 4, 'omitnan');

Tclim(Tclim==0) = NaN;

climFmicro = clim_MICRO ./ Tclim;
climFnano  = clim_NANO  ./ Tclim;
climFpico  = clim_PICO  ./ Tclim;

save('ClimFphyto1998-2024.mat',"climFmicro","climFnano","climFpico");
