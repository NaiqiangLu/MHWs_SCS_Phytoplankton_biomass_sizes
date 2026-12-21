% 读取 GLORYS 混合层深度（mlotst），截取南海区域
clc,clear;close all;
file='cmems_mod_glo_phy_my_0.083deg_P1D-m_19980101_20031231.nc';
finfo=ncinfo(file);

lon=ncread(file,'longitude');
lat=ncread(file,'latitude');

x=find(lon>=100 & lon<=125);
y=find(lat>=0 & lat<=25);

lon=lon(x); lat=lat(y);

mld=ncread(file,'mlotst');

mld=mld(x,y,1);

%% 逐日 MLD 插值至 0.25° 网格，按时间拼接（1998–2024）
clc; clear; close all;

dataDir = 'E:\第二篇\ML_irradiance\混合层深度daily_1998_2024';
outFile = 'mld1998-2024_0.25.mat';

files = dir(fullfile(dataDir,'cmems_mod_glo_phy_my_0.083deg_P1D-m_*.nc'));
fnames = sort({files.name});

load sst_Lon_Lat.mat

[Lon025,Lat025] = meshgrid(Lon,Lat);

file0 = fullfile(dataDir,fnames{1});

lon = ncread(file0,'longitude');
lat = ncread(file0,'latitude');

x = find(lon>=100 & lon<=125);
y = find(lat>=0 & lat<=25);

lon = lon(x);
lat = lat(y);

[Lon083,Lat083] = meshgrid(lon,lat);

total_days = 0;

% 按文件统计天数，确定时间维长度。
for i = 1:numel(fnames)

    info = ncinfo(fullfile(dataDir,fnames{i}),'mlotst');
    total_days = total_days + info.Size(3);

end

fprintf('总天数 = %d\n', total_days);

nx = length(Lon);
ny = length(Lat);

MLD = nan(nx,ny,total_days,'single');

t0 = 1;

for i = 1:numel(fnames)

    f = fullfile(dataDir,fnames{i});
    fprintf('Processing %s\n',fnames{i});

    mld = ncread(f,'mlotst');

    mld = mld(x,y,:);

    nt = size(mld,3);

    for t = 1:nt

        mld_day = squeeze(mld(:,:,t))';

        mld_day(mld_day < 0) = nan;

        MLD(:,:,t0) = interp2(Lon083,Lat083,mld_day,...
                             Lon025,Lat025,'linear');

        t0 = t0 + 1;

    end

end

if t0-1 ~= total_days
    error('时间拼接出错');
end

disp('0.25° MLD数据生成完成');

save(outFile,'MLD','Lon','Lat','-v7.3');

disp('已保存 mld1998-2024_0.25.mat');

%% 插值后的混合层深度分布
clc,clear;close all;

load mld1998_2024_0.25.mat

mld=nanmean(MLD(:,:,335:365),3);

figure('Position',[100 100 900 800]);

m_proj('mercator','lon',[105 125],'lat',[0 25]);

m_pcolor(Lon, Lat, mld);
shading interp;

m_gshhs_i('patch',[0.7 0.7 0.7]);
m_grid('linestyle','none','box','on','tickdir','in');

colormap(m_colmap('jet'));
colorbar('location','southoutside');

title('MLD');
