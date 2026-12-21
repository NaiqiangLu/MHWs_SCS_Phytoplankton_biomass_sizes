%% 热浪期间的上升流指数异常（1998–2024）
clear;clc;close all;

load UI&curl1998-2024.mat
load UI_Curl_clim1998_2024.mat

load CCMP_wind1998_2024.mat
load climWind_1998_2024.mat

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');

mUI_VN = squeeze(UI_VNclim(:,:,loc_plot));
mUI_LZ =squeeze(UI_LZclim(:,:,loc_plot));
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

VUI_VN = nan(size(UI_VN,1),size(UI_VN,2));
RUI_VN = nan(size(UI_VN,1),size(UI_VN,2));
VUI_LZ = nan(size(UI_LZ,1),size(UI_LZ,2));
UWinds = nan(size(ws,1),size(ws,2));
VWinds = nan(size(ws,1),size(ws,2));
% SigMaskVN_val   = nan(size(UI_VN,1),size(UI_VN,2));
% SigMaskVN_per   = nan(size(UI_VN,1),size(UI_VN,2));
% SigMaskLZ_val   = nan(size(UI_LZ,1),size(UI_LZ,2));

% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    vui_vn = nan(size(period_mhw,1),1);
    rui_vn = nan(size(period_mhw,1),1);
    vui_lz = nan(size(period_mhw,1),1);
    uwinds=nan(size(period_mhw,1),1);
    vwinds=nan(size(period_mhw,1),1);
    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_ui_vn = squeeze(UI_VN(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_ui_vn = squeeze(mUI_VN(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        mhw_ui_lz = squeeze(UI_LZ(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_ui_lz = squeeze(mUI_LZ(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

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

        vui_vn(loc) = nanmean(mhw_ui_vn - clim_ui_vn);

        rui_vn(loc) = nanmean(((mhw_ui_vn - clim_ui_vn)./clim_ui_vn).*100);

        vui_lz(loc) = nanmean(mhw_ui_lz - clim_ui_lz);
    end

    % 同一格点的各次有效事件等权平均。
    VUI_VN(loc_here(1),loc_here(2)) =nanmean(vui_vn);
    RUI_VN(loc_here(1),loc_here(2))= nanmean(rui_vn);

    VUI_LZ(loc_here(1),loc_here(2)) =nanmean(vui_lz);

    UWinds(loc_here(1),loc_here(2)) = nanmean(uwinds);
    VWinds(loc_here(1),loc_here(2)) = nanmean(vwinds);

    % if sum(~isnan(vui_vn)) > 1
    %     [h,p] = ttest(vui_vn,0,'Alpha',0.05);
    %     if h==1
    %         SigMaskVN_val(loc_here(1),loc_here(2)) = 1;
    %     else
    %         SigMaskVN_val(loc_here(1),loc_here(2)) = 0;
    %     end
    % end
    % if sum(~isnan(vui_lz)) > 1
    %     [h,p] = ttest(vui_lz,0,'Alpha',0.05);
    %     if h==1
    %         SigMaskLZ_val(loc_here(1),loc_here(2)) = 1;
    %     else
    %         SigMaskLZ_val(loc_here(1),loc_here(2)) = 0;
    %     end
    % end
    % if sum(~isnan(rui_vn)) > 1
    %     [h,p] = ttest(rui_vn,0,'Alpha',0.05);
    %     if h==1
    %         SigMaskVN_per(loc_here(1),loc_here(2)) = 1;
    %     else
    %         SigMaskVN_per(loc_here(1),loc_here(2)) = 0;
    %     end
    % end

end
toc

%% 越南近岸上升流指数相对异常
[Lon2, Lat2] = meshgrid(Lon, Lat);

figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[105 115],'lat',[5 18]);
m_contourf(Lon, Lat, RUI_VN', 50, 'linestyle', 'none');
shading interp

% hold on;
% [i, j] = find(SigMaskVN_per==1);
% m_scatter(Lon(i), Lat(j), 2.5, 'k', 'filled');

hold on
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1,'fontsize',16,...
    'xtick',106:3:123,'ytick',0:3:25);

colormap(m_colmap('diverging',20));
caxis([-60,  60]);

cb = colorbar("southoutside");
set(cb,'linewidth',1,'fontsize',16,'edgecolor','k','YTick',-60:20:60);
set(get(cb,'ylabel'),'string','UI anomaly(%)','FontSize',18,'FontName','Times New Roman');
% title(cb,'(%)','FontSize',14,'FontName','Times New Roman');
title('Upwelling index during MHWs.','fontname','times','FontSize',18,'FontWeight','bold');

%% 越南近岸上升流指数异常
tic
figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[105 115],'lat',[5 18]);
m_contourf(Lon, Lat, VUI_VN', 50, 'linestyle', 'none');
shading interp

hold on
skip = 2;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    UWinds(1:skip:end,1:skip:end)', ...
    VWinds(1:skip:end,1:skip:end)', ...
    'k');

% hold on;
% [i, j] = find(SigMaskVN_val==1);
% m_scatter(Lon(i), Lat(j), 2.5, 'k', 'filled');

hold on
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1,'fontsize',16,...
    'xtick',106:3:123,'ytick',0:3:25);

colormap(m_colmap('diverging',20));
caxis([-2.5, 2.5]);

cb = colorbar("southoutside");
set(cb,'linewidth',1,'fontsize',16,'edgecolor','k','YTick',-2.5:1:2.5);
set(get(cb,'ylabel'),'string','UI (m^{2} s^{-1})','FontSize',18,'FontName','Times New Roman');

title('Upwelling index during MHWs.','fontname','times','fontsize',18,'FontWeight','bold');
toc

%% 吕宋近岸上升流指数异常
tic
figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[116 123],'lat',[16 24]);
m_contourf(Lon, Lat, VUI_LZ', 50, 'linestyle', 'none');
shading interp

hold on
skip = 2;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    UWinds(1:skip:end,1:skip:end)', ...
    VWinds(1:skip:end,1:skip:end)', ...
    'k');

% hold on;
% [i, j] = find(SigMaskLZ_val==1);
% m_scatter(Lon(i), Lat(j), 2.5, 'k', 'filled');

hold on
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1,'fontsize',16,...
    'xtick',106:3:123,'ytick',0:3:25);

colormap(m_colmap('diverging',20));
caxis([-2, 2]);

cb = colorbar("southoutside");
set(cb,'linewidth',1,'fontsize',16,'edgecolor','k','YTick',-2.5:1:2.5);
set(get(cb,'ylabel'),'string','UI (m^{2} s^{-1})','FontSize',18,'FontName','Times New Roman');

title('Upwelling index during MHWs.','fontname','times','fontsize',18,'FontWeight','bold');
toc
