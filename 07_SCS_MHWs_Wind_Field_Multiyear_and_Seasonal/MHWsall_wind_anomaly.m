%% 热浪期间的海表风速及风矢量异常（1998–2024）
clear;clc;close all;

load CCMP_wind1998_2024.mat
load climWind_1998_2024.mat

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');

mWindS = squeeze(ws_clim(:,:,loc_plot));
mU = squeeze(u_clim(:,:,loc_plot));
mV = squeeze(v_clim(:,:,loc_plot));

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

ValWindS = nan(size(ws,1),size(ws,2));
RWindS = nan(size(ws,1),size(ws,2));
UWinds = nan(size(ws,1),size(ws,2));
VWinds = nan(size(ws,1),size(ws,2));
SigMask_val   = nan(size(ws,1),size(ws,2));
SigMask_per   = nan(size(ws,1),size(ws,2));

% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    valwinds = nan(size(period_mhw,1),1);
    rwinds = nan(size(period_mhw,1),1);
    uwinds=nan(size(period_mhw,1),1);
    vwinds=nan(size(period_mhw,1),1);

    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_ws = squeeze(ws(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_ws = squeeze(mWindS(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));
        mhw_ws(mhw_ws< 0)  = NaN;
        clim_ws(clim_ws< 0)= NaN;

        mhw_u = squeeze(u(loc_here(1),loc_here(2),...
            mhw_time-datenum(1998,1,1)+1));

        clim_u = squeeze(mU(loc_here(1),loc_here(2),...
            mhw_time-datenum(1998,1,1)+1));

        mhw_v = squeeze(v(loc_here(1),loc_here(2),...
            mhw_time-datenum(1998,1,1)+1));

        clim_v = squeeze(mV(loc_here(1),loc_here(2),...
            mhw_time-datenum(1998,1,1)+1));

        % 分别计算事件期间东向和北向风分量的平均异常。
        uwinds(loc) = nanmean(mhw_u - clim_u);
        vwinds(loc) = nanmean(mhw_v - clim_v);
        % uwinds(loc) = nanmean(mhw_u);
        % vwinds(loc) = nanmean(mhw_v);

        valwinds(loc) = nanmean(mhw_ws - clim_ws);

        rwinds(loc) = nanmean(((mhw_ws - clim_ws)./clim_ws).*100);
    end

    % 同一格点的各次有效事件等权平均。
    ValWindS(loc_here(1),loc_here(2)) =nanmean(valwinds);

    RWindS(loc_here(1),loc_here(2))= nanmean(rwinds);

    UWinds(loc_here(1),loc_here(2)) = nanmean(uwinds);
    VWinds(loc_here(1),loc_here(2)) = nanmean(vwinds);

    if sum(~isnan(valwinds)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(valwinds,0,'Alpha',0.05);

        if h==1
            SigMask_val(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_val(loc_here(1),loc_here(2)) = 0;
        end
    end

    if sum(~isnan(rwinds)) > 1
        [h,p] = ttest(rwinds,0,'Alpha',0.05);

        if h==1
            SigMask_per(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_per(loc_here(1),loc_here(2)) = 0;
        end
    end

end
toc

%% 风速相对异常和风矢量异常
[Lon2, Lat2] = meshgrid(Lon, Lat);
figure('Position',[200,200,1000,900],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon, Lat, RWindS', 50, 'linestyle', 'none');
shading interp

hold on
skip = 4;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    UWinds(1:skip:end,1:skip:end)', ...
    VWinds(1:skip:end,1:skip:end)', ...
    'k');

hold on
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',16,...
    'xtick',[106:5:123],'ytick',[0:5:25]);

colormap(nclCM(156,20));
caxis([-40,  40]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k');
set(get(cb,'ylabel'),'string','Wind Speed anomaly(%)','FontSize',20,'FontName','Times New Roman');
title('Wind Speed anomaly during MHWs','FontSize',16,'FontWeight','bold');

%% 风速绝对异常和风矢量异常
[Lon2, Lat2] = meshgrid(Lon, Lat);
tic
figure('Position',[200,200,1000,900],'Resize','on','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon, Lat, ValWindS', 50, 'linestyle', 'none');
shading interp
hold on
skip = 4;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    UWinds(1:skip:end,1:skip:end)', ...
    VWinds(1:skip:end,1:skip:end)', ...
    'k');

hold on;
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',16,...
    'xtick',[106:5:123],'ytick',[0:5:25]);

colormap(nclCM(156,20));
caxis([-3.5,  3.5]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k');
set(get(cb,'ylabel'),'string','Wind Speed anomaly(m/s)','FontSize',18,'FontName','Times New Roman');
title('Wind Speed anomaly during MHWs','FontSize',16,'FontWeight','bold');
