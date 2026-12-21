%% Cphyto 逐日气候态（1998–2024）
clc; clear; close all;
tic

data_path = 'G:\第二篇\BBP_1998_2024';
load(fullfile(data_path,'Cphyto_025.mat'));

[ni,nj,ndays] = size(Cphyto);
fprintf('Cphyto size: %d x %d x %d\n',ni,nj,ndays);

Cphyto(Cphyto< 0) = NaN;

dates_all = datetime(1998,1,1):datetime(2024,12,31);

if length(dates_all) ~= ndays
    error('时间长度与数据天数不一致');
end

Cphyto_sum   = zeros(ni,nj,366);
Cphyto_count = zeros(ni,nj,366);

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

    data = Cphyto(:,:,d);

    valid = ~isnan(data);

    tmp = data;
    tmp(~valid) = 0;

    Cphyto_sum(:,:,doy) = Cphyto_sum(:,:,doy) + tmp;
    Cphyto_count(:,:,doy) = Cphyto_count(:,:,doy) + valid;

    if mod(d,365)==0
        fprintf('Processed %d / %d\n',d,ndays);
    end

end

Cphyto_clim = Cphyto_sum ./ Cphyto_count;
Cphyto_clim(Cphyto_count==0) = NaN;

save(fullfile(data_path,'climCphyto.mat'),'Cphyto_clim','Lon','Lat','-v7.3');

fprintf('Cphyto climatology saved to climbbp.mat\n');

toc

%% Cphyto/Chl-a 逐日气候态（1998–2024）
clc; clear; close all;
tic

data_path = 'G:\第二篇\BBP_1998_2024';
load(fullfile(data_path,'cellpigment_025.mat'));

[ni,nj,ndays] = size(cellpig);
fprintf('cellpig size: %d x %d x %d\n',ni,nj,ndays);

cellpig(cellpig< 0) = NaN;

dates_all = datetime(1998,1,1):datetime(2024,12,31);

if length(dates_all) ~= ndays
    error('时间长度与数据天数不一致');
end

cellpig_sum   = zeros(ni,nj,366);
cellpig_count = zeros(ni,nj,366);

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

    data = cellpig(:,:,d);

    valid = ~isnan(data);

    tmp = data;
    tmp(~valid) = 0;

    cellpig_sum(:,:,doy) = cellpig_sum(:,:,doy) + tmp;
    cellpig_count(:,:,doy) = cellpig_count(:,:,doy) + valid;

    if mod(d,365)==0
        fprintf('Processed %d / %d\n',d,ndays);
    end

end

cellpig_clim = cellpig_sum ./ cellpig_count;
cellpig_clim(cellpig_count==0) = NaN;

save(fullfile(data_path,'climCellpig.mat'),...
    'cellpig_clim','Lon','Lat','-v7.3');

fprintf('cellpig climatology saved to climcellpig.mat\n');

toc

%% 碳与叶绿素比值分布
clc,clear;
load climCellpig.mat
load sst_Lon_Lat.mat
cellpig_clim90=nanmean(cellpig_clim(:,:,335:366),3);

figure('pos',[100 100 900 800]);
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_pcolor(Lon,Lat,cellpig_clim90);
shading interp;
hold on;
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.7,0.7,0.7]);
m_grid('linestyle','none','box','on','linewidth',1,'fontsize',18);

hold on
colormap(m_colmap('jet'));
cb=colorbar;
caxis([0  100]);
set(cb,'tickdir','in');
set(cb,'linewidth',1,'fontsize',22,'edgecolor','k','FontName','Times New Roman');
set(get(cb,'ylabel'),'string','cellular pigmentation(θ)','FontSize',20,'FontName','Times New Roman','FontWeight','bold');
