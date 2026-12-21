%% 逐日 Chl-a 插值至 0.25° SST 网格（1998–2024）
clear; clc;close all;

load sst_Lon_Lat.mat
x2 = find(Lon>=100 & Lon<=125);
y2 = find(Lat>=0 & Lat<=25);
Lon = Lon(x2);
Lat = Lat(y2);

load chla_lat_lon
x1 = find(lon>=100 & lon<=125);
y1 = find(lat>=0 & lat<=25);
lon = lon(x1);
lat = lat(y1);

[Lon_004, Lat_004] = meshgrid(lon, lat);
[Lon_025, Lat_025] = meshgrid(Lon, Lat);

chla_full = [];

for i = 1998:2024
    load(['chla_' num2str(i)]);

    chl = Chla(x1, y1, :);
    chl(chl < 0 ) = nan;

    cchl = nan(length(Lat), length(Lon), size(chl,3));

    for j = 1:size(chl,3)
        chll = interp2(Lon_004, Lat_004, chl(:,:,j)', ...  % 逐日插值，输出为纬度 × 经度
                       Lon_025, Lat_025, 'linear');

        cchl(:,:,j) = chll;
    end

    t_index = (datenum(i,1,1):datenum(i,12,31)) ...
              - datenum(1998,1,1) + 1;

    chla_full(:,:,t_index) = cchl;
end

save('Chla_19982024_interp025.mat', ...
     'Lon','Lat','chla_full','-v7.3');

%% Chl-a 逐日气候态插值
clear; clc;close all;

load sst_Lon_Lat
x2 = find(Lon>=100 & Lon<=125);
y2 = find(Lat>=0 & Lat<=25);
Lon = Lon(x2);
Lat = Lat(y2);

load chla_lat_lon
x1 = find(lon>=100 & lon<=125);
y1 = find(lat>=0 & lat<=25);
lon = lon(x1);
lat = lat(y1);

load climchl_1998_2024.mat

climchl0 = climchl(x1, y1, :);   % 先截取研究区，再逐日插值

[Lon_004, Lat_004] = meshgrid(lon, lat);
[Lon_025, Lat_025] = meshgrid(Lon, Lat);

climchla = nan(length(Lat), length(Lon), size(climchl0,3));

for j = 1:size(climchl0,3)

    data = climchl0(:,:,j)';

    chll = interp2(Lon_004, Lat_004, data, ...
                   Lon_025, Lat_025, 'linear');

    climchla(:,:,j) = chll;
end

save('Chla_clim.mat','Lon','Lat','climchla','-v7.3');

%% 气候态第 60 天的 Chl-a 分布
clc,clear;
load Chla_clim.mat
climchl60=climchla(:,:,60);

figure('Position',[100 100 1000 1000]);
m_proj('equidistant','lon',[100 125],'lat',[0 25]);
m_contourf(Lon,Lat,climchl60,500,'linestyle','none');
shading interp;
hold on;
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.7,0.7,0.7]);
m_grid('linestyle','none','box','on','linewidth',1,'fontsize',26);

hold on
colormap(m_colmap('jet',18));
cb=colorbar;
caxis([0  0.8]);
set(cb,'tickdir','in');
set(cb,'linewidth',1,'fontsize',28,'edgecolor','k','FontName','Times New Roman');
set(cb,'YTick',0:0.2:0.8);
set(get(cb,'ylabel'),'string','Chla(​mg/m^{3})','FontSize',30,'FontName','Times New Roman','FontWeight','bold');
