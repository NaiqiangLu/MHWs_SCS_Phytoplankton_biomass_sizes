%% 查看 GlobColour BBP 文件及经纬度
clc,clear;close all;
file1='L3m_19980125__576853982_4_GSM-SWF_BBP_DAY_00.nc';
fileinfo=ncinfo("L3m_19980101__576853982_4_GSM-SWF_BBP_DAY_00.nc");
BBP=ncread(file1,'BBP_mean');
lat=ncread(file1,'lat');  lon=ncread(file1,'lon');

%% 按日期合并逐日 BBP 文件
clc; clear; close all;
data_path = 'E:\第二篇\BBP_1998_2024\';

filelist = dir(fullfile(data_path,'*.nc'));

[~,idx] = sort({filelist.name});  % 文件名中的日期决定时间顺序。
filelist = filelist(idx);

nfile = length(filelist);   % 1998–2024 年共 9862 天

file1 = fullfile(data_path,filelist(1).name);

lat = ncread(file1,'lat');
lon = ncread(file1,'lon');

nlon = length(lon);
nlat = length(lat);

BBP = nan(nlon,nlat,nfile,'double');

failedFiles = {};
for i = 1:nfile

    file = fullfile(data_path,filelist(i).name);

    try
        bbp_day = ncread(file,'BBP_mean');

        BBP(:,:,i) = double(bbp_day);

    catch
        failedFiles{end+1} = filelist(i).name;  % 读取失败的日期保留 NaN
    end

    if mod(i,500)==0
        disp(['已读取 ',num2str(i),' / ',num2str(nfile)])
    end

end

save('BBP_1998_2024.mat','BBP','lon','lat','-v7.3')

disp('BBP数据读取完成并保存为MAT文件')

%% 4 km 网格上的 BBP 分布
clc,clear;close all;
load BBP_1998_2024.mat
bbp90=nanmean(BBP(:,:,334:424),3);

figure('pos',[10 10 1000 1000]);
m_proj('equidistant','lon',[100 125],'lat',[0 25]);
m_contourf(lon,lat,bbp90',300,'linestyle','none');
shading interp;
hold on;
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.7,0.7,0.7]);
m_grid('linestyle','none','box','on','linewidth',1,'fontsize',26);

hold on;
colormap(m_colmap('jet',20));
cb=colorbar;
caxis([0  0.01]);
set(cb,'tickdir','in');
set(cb,'linewidth',1,'fontsize',28,'edgecolor','k','FontName','Times New Roman');
% set(cb,'YTick',0:0.2:0.8);
set(get(cb,'ylabel'),'string','bbp','FontSize',30,'FontName','Times New Roman','FontWeight','bold');

%% 由 BBP 估算 Cphyto 并插值至 0.25° 网格
clear; clc; close all;

load sst_Lon_Lat

x2 = find(Lon>=100 & Lon<=125);
y2 = find(Lat>=0 & Lat<=25);

Lon = Lon(x2);
Lat = Lat(y2);

nlon = length(Lon);
nlat = length(Lat);

[Lon025, Lat025] = meshgrid(Lon, Lat);

m = matfile('BBP_1998_2024.mat');

lon = m.lon;
lat = m.lat;

x1 = find(lon>=100 & lon<=125);
y1 = find(lat>=0 & lat<=25);

lon_cut = lon(x1);
lat_cut = lat(y1);

[Lon04, Lat04] = meshgrid(lon_cut, lat_cut);

ntime = size(m,'BBP',3);

Cphyto = nan(nlat, nlon, ntime, 'single');

for j = 1:ntime

    bbp_day = m.BBP(x1, y1, j);

    bbp_day = bbp_day';

    bbp_day(bbp_day < 0) = NaN;

    cphyto_day = 13000 .* (bbp_day - 0.00098);  % 由 BBP 估算浮游植物碳浓度（mg C m^-3）
    cphyto_day(cphyto_day < 0) = NaN;

    tmp = interp2(Lon04, Lat04, cphyto_day, ...
                  Lon025, Lat025, 'linear');

    Cphyto(:,:,j) = single(tmp);

    if mod(j,500)==0
        fprintf('processing %d / %d\n', j, ntime);
    end

end

save('Cphyto_025.mat', "Cphyto", "Lat", "Lon", "-v7.3");

disp('✅ Cphyto 0.25°（经纬度插值）计算完成');

%% Cphyto 分布
clc,clear;close all;
load Cphyto_025.mat
Cphyto90=nanmean(Cphyto(:,:,334:424),3);

load sst_Lon_Lat.mat

figure('pos',[10 10 1000 1000]);

m_proj('equidistant','lon',[100 125],'lat',[0 25]);
m_contourf(Lon,Lat,Cphyto90,100,'linestyle','none');
shading interp;
hold on;
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.7,0.7,0.7]);
m_grid('linestyle','none','box','on','linewidth',1,'fontsize',26);

hold on;
colormap(m_colmap('jet',20));
cb=colorbar;
caxis([0  30]);
set(cb,'tickdir','in');
set(cb,'linewidth',1,'fontsize',28,'edgecolor','k','FontName','Times New Roman');
% set(cb,'YTick',0:0.2:0.8);
set(get(cb,'ylabel'),'string','Cphyto','FontSize',30,'FontName','Times New Roman','FontWeight','bold');

%% 计算碳与叶绿素的比值
clear,clc,close all;
load Cphyto_025.mat
load Chla_19982024_interp025.mat
chla_full(chla_full<0 )=nan;
cellpig=Cphyto./chla_full;                  % 碳与叶绿素浓度之比

save('cellpigment_025.mat',"Lon",'Lat',"cellpig");

%% Cphyto/Chl-a 分布
clc,clear;close all;
load cellpigment_025.mat
Cp90=nanmean(cellpig(:,:,334:424),3);

load sst_Lon_Lat.mat

figure('pos',[100 100 1000 900]);
m_proj('equidistant','lon',[100 125],'lat',[0 25]);
m_contourf(Lon,Lat,Cp90,100,'linestyle','none');
shading interp;

hold on;
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.7,0.7,0.7]);
m_grid('linestyle','none','box','on','linewidth',1,'fontsize',26);

hold on;
colormap(m_colmap('jet',20));
cb=colorbar;
caxis([0  140]);
set(cb,'tickdir','in');
set(cb,'linewidth',1,'fontsize',30,'edgecolor','k','FontName','Times New Roman');
set(get(cb,'ylabel'),'string','Cp','FontSize',30,'FontName','Times New Roman','FontWeight','bold');
