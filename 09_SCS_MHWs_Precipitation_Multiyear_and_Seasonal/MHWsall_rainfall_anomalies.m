%% 热浪期间的降水量异常（1998–2024）
clear;clc;close all;

load Rain_19982024_interp025.mat
Rain = permute(Rain,[2 1 3]);

load Clim_precipitation.mat
Precip_clim=permute(Precip_clim,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mPrecip = squeeze(Precip_clim(:,:,loc_plot));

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

VPrecip = nan(size(Rain,1),size(Rain,2));
RPrecip = nan(size(Rain,1),size(Rain,2));
SigMask_val   = nan(size(Rain,1),size(Rain,2));
SigMask_per   = nan(size(Rain,1),size(Rain,2));
% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    vprecip = nan(size(period_mhw,1),1);
    rprecip = nan(size(period_mhw,1),1);
    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_precip = squeeze(Rain(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_precip = squeeze(mPrecip(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        % 每场热浪只对事件内有观测的日期求平均。
        vprecip(loc) = nanmean(mhw_precip - clim_precip);

        rprecip(loc) = nanmean(((mhw_precip - clim_precip)./clim_precip).*100);
    end

    % 同一格点的各次有效事件等权平均。
    VPrecip(loc_here(1),loc_here(2)) =nanmean(vprecip);

    RPrecip(loc_here(1),loc_here(2))= nanmean(rprecip);

    if sum(~isnan(vprecip)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(vprecip,0,'Alpha',0.05);

        if h==1
            SigMask_val(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_val(loc_here(1),loc_here(2)) = 0;
        end
    end

    if sum(~isnan(rprecip)) > 1
        [h,p] = ttest(rprecip,0,'Alpha',0.05);

        if h==1
            SigMask_per(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_per(loc_here(1),loc_here(2)) = 0;
        end
    end

end
toc

%% 降水量绝对异常和相对异常
tic
figure('Position',[200,200,900,800]);
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon, Lat, VPrecip', 80, 'linestyle', 'none');
shading interp

hold on;
[i, j] = find(SigMask_val==1);
m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');
m_gshhs_i('linewidth', 1.1, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1,'fontsize',16,...
    'xtick',[107:5:123],'ytick',[0:5:25]);

colormap(m_colmap('diverging',12));
caxis([-3.5,  3.5]);

cb = colorbar("southoutside");
set(cb,'linewidth',1,'fontsize',16,'edgecolor','k');
set(get(cb,'ylabel'),'string',' Precipitation anomalies (mm)','FontSize',18,'FontName','Times New Roman');
% title(cb,'(%)','FontSize',18,'FontName','Times New Roman'); %给colorbar加
title('Precipitation anomalies during MHWs.','fontsize',20,'FontName','times');
toc

tic
figure('Position',[200,200,900,800]);
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon, Lat, RPrecip', 80, 'linestyle', 'none');
shading interp

hold on;
[i, j] = find(SigMask_val==1);
m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');
m_gshhs_i('linewidth', 1.1, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1,'fontsize',16,...
    'xtick',[106:5:123],'ytick',[0:5:25]);

colormap(m_colmap('diverging',12));
caxis([-50,  50]);

cb = colorbar("southoutside");
set(cb,'linewidth',1,'fontsize',16,'edgecolor','k');
set(get(cb,'ylabel'),'string',' Precipitation anomalies (mm)','FontSize',18,'FontName','Times New Roman');
% title(cb,'(%)','FontSize',18,'FontName','Times New Roman'); %给colorbar加
title('Precipitation anomalies during MHWs.','fontsize',20,'FontName','times');
toc
