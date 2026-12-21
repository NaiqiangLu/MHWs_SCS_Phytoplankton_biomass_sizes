%% 热浪期间的混合层平均辐照度异常（1998–2024）
clear;clc;close all;

load Ibar1998_2024_corrected.mat
Ibar = permute(Ibar,[2 1 3]);

load Ibarclim_corrected_1998_2024.mat
Ibarclim=permute(Ibarclim,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mIbar = squeeze(Ibarclim(:,:,loc_plot));
%% 根据逐日 SST 识别热浪
load sst_19822025.mat
[MHW,smclim,m90,mhw_ts]=detect(sst_full,datenum(1982,1,1):datenum(2025,12,31),...
    datenum(1995,1,1),datenum(2024,12,31),...
    datenum(1998,1,1),datenum(2024,12,31),'Threshold',0.9);

%% 逐格统计各次热浪的平均异常
mhw = MHW{:,:};
VIbar = nan(size(Ibar,1),size(Ibar,2));
% RIbar = nan(size(Ibar,1),size(Ibar,2));
SigMask_val   = nan(size(Ibar,1),size(Ibar,2));
% SigMask_per   = nan(size(Ibar,1),size(Ibar,2));

% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');
for m = 1:size(loc_full,1)
    loc_here = loc_full(m,:);
    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'),datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    vibar = nan(size(period_mhw,1),1);
    % ribar = nan(size(period_mhw,1),1);
    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_ibar = squeeze(Ibar(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_ibar = squeeze(mIbar(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        % 每场热浪只对事件内有观测的日期求平均。
        vibar(loc) = nanmean(mhw_ibar - clim_ibar);
        % ribar(loc) = nanmean(((mhw_ibar - clim_ibar)./clim_ibar).*100);
    end

    % 同一格点的各次有效事件等权平均。
    VIbar(loc_here(1),loc_here(2)) =nanmean(vibar);
    % RIbar(loc_here(1),loc_here(2))= nanmean(ribar);

    if sum(~isnan(vibar)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(vibar,0,'Alpha',0.05);
        if h==1
            SigMask_val(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_val(loc_here(1),loc_here(2)) = 0;
        end
    end
    % if sum(~isnan(ribar)) > 1
    %     [h,p] = ttest(ribar,0,'Alpha',0.05);
    %     if h==1
    %         SigMask_per(loc_here(1),loc_here(2)) = 1;
    %     else
    %         SigMask_per(loc_here(1),loc_here(2)) = 0;
    %     end
    % end
end

%% 辐照度相对异常
% figure('Position',[200,200,900,800]);
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon, Lat, RIbar', 50, 'linestyle', 'none');
% shading interp
% hold on;
% [i, j] = find(SigMask_per==1);
% m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');
% m_gshhs_i('linewidth', 1.5, 'color', 'k');
% m_gshhs_i('patch', [.7 .7 .7]);
% m_grid('linestyle','none','linewidth',1,'fontsize',20,...
%     'xtick',[106:5:123],'ytick',[0:5:25]，'fontname','times');
% colormap(m_colmap('diverging',14));
% caxis([-55,  55]);
% cb = colorbar("southoutside");
% set(cb,'YTick',-50:10:50);
% set(cb,'linewidth',1,'fontsize',12,'edgecolor','k'，'fontname','times');
% set(get(cb,'ylabel'),'string','μMol quanta m^{-2} s^{-1}','FontSize',18,'FontName','Times New Roman');
% % title(cb,'(%)','FontSize',16,'FontName','Times New Roman');
% % title('Mixed layer-averaged irradiance during MHWs.','FontSize',12,'FontWeight','bold');

%% 辐照度绝对异常
figure('Position',[200,200,900,800],'Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon, Lat, VIbar',100, 'linestyle', 'none');
shading interp;
hold on
[i,j] = find(SigMask_val==1);
m_scatter(Lon(i), Lat(j),2,'k','filled');
m_gshhs_l('patch',[.8 .8 .8],'EdgeColor','k','LineWidth',1.5);
m_grid('linestyle','none','linewidth',2,'fontsize',22,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(405,14));
caxis([-5,  5]);
cb = colorbar("southoutside");
set(cb,'LineWidth',2,'FontSize',18,'Color','k','FontName','Times New Roman');
set(get(cb,'ylabel'),'string','Mol photons m^{-2}d^{-1}','FontSize',20,'FontName','Times New Roman');
cb.Ticks=[-5:2:5];
hold on
lon_box = [107.5 113.5 113.5 107.5 107.5];
lat_box = [8.5   8.5   13.5   13.5   8.5];
m_line(lon_box, lat_box, 'color','red','linewidth',2);
lon_box = [117   121    121 117  117];
lat_box = [16.5  16.5   21  21  16.5];
m_line(lon_box, lat_box, 'color','k','linewidth',2);
