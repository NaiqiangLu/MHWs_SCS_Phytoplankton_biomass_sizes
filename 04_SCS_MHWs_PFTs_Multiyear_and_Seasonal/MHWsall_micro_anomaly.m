%% 热浪期间的 Fmicro 异常（1998–2024）
clear;clc;close all;

load Fphyto1998-2024.mat
Fmicro(Fmicro< 0)=nan;
Fmicro = permute(Fmicro,[2 1 3]);

load ClimFphyto1998-2024.mat
climFmicro=permute(climFmicro,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mFmicro = squeeze(climFmicro(:,:,loc_plot));

%% 根据逐日 SST 识别热浪
load sst_19822025.mat
tic
[MHW,smclim,m90,mhw_ts]=detect(sst_full,datenum(1982,1,1):datenum(2025,12,31),...
    datenum(1995,1,1),datenum(2024,12,31),...
    datenum(1998,1,1),datenum(2024,12,31),'Threshold',0.9);
toc

%% 逐格统计各次热浪的平均异常
tic
mhw = MHW{:,:};

RFmicro = nan(size(Fmicro,1),size(Fmicro,2));
SigMask   = nan(size(Fmicro,1),size(Fmicro,2));

% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    rfmicro = nan(size(period_mhw,1),1);
    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_micro = squeeze(Fmicro(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_micro = squeeze(mFmicro(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        % 粒级比例与同期气候态之差乘以 100，单位为百分点。
        vfmicro(loc) = nanmean(mhw_micro - clim_micro);
        rfmicro(loc) = nanmean((mhw_micro - clim_micro).*100);
    end

    % 同一格点的各次有效事件等权平均。
    RFmicro(loc_here(1),loc_here(2))= nanmean(rfmicro);

    if sum(~isnan(rfmicro)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(rfmicro,0,'Alpha',0.05);

        if h==1
            SigMask(loc_here(1),loc_here(2)) = 1;
        else
            SigMask(loc_here(1),loc_here(2)) = 0;
        end
    end

end
toc

%% Fmicro 异常（百分点）
tic
figure('Position',[200,200,900,800],'Color','w');

m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon, Lat, RFmicro', 80, 'linestyle', 'none');
shading interp

hold on;
[i, j] = find(SigMask==1);
m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');

m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);

m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',107:5:123,'ytick',0:5:25,'fontname','times');

colormap(nclCM(227,18));
caxis([-6   6]);

% cb = colorbar('southoutside');
% set(cb,'YTick',-6:2:6);
% set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k');
% set(get(cb,'ylabel'),'string','Fmicro anomaly (%)','FontSize',20,'FontName','Times New Roman');
% title(cb,'(%)','FontSize',14,'FontName','Times New Roman');
% title('Fmicro Anomaly during MHWs','FontSize',18,'FontWeight','bold');

hold on
lon_box = [107.5 113.5 113.5 107.5  107.5];
lat_box = [8.5   8.5  13.5   13.5  8.5];
m_line(lon_box, lat_box, 'color','red','linewidth',2);
hold on
lon_box = [117   121   121  117  117];
lat_box = [16.5    16.5    21    21   16.5];
m_line(lon_box, lat_box, 'color','k','linewidth',2);

%% 区域数据
lon1_min = 109; lon1_max = 111;
lat1_min = 10;   lat1_max = 12;

ix1 = find(Lon >= lon1_min & Lon <= lon1_max);
iy1 = find(Lat >= lat1_min & Lat <= lat1_max);

RF_region1 = RFmicro(ix1, iy1);
RF_region1 = RF_region1(:);
RF_region1 = RF_region1(~isnan(RF_region1));

mean1 = mean(RF_region1);
std1  = std(RF_region1,1);
min1  = min(RF_region1);

lon2_min = 118.5;   lon2_max = 121;
lat2_min = 18;  lat2_max = 20;

ix2 = find(Lon >= lon2_min & Lon <= lon2_max);
iy2 = find(Lat >= lat2_min & Lat <= lat2_max);

RF_region2 = RFmicro(ix2, iy2);
RF_region2 = RF_region2(:);
RF_region2 = RF_region2(~isnan(RF_region2));

mean2 = mean(RF_region2);
std2  = std(RF_region2,1);
min2  = min(RF_region2);
