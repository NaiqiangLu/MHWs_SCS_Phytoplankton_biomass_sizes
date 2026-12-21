%% 各季热浪期间的混合层平均辐照度异常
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
mIbar=squeeze(Ibarclim(:,:,loc_plot));

%% 根据逐日 SST 识别热浪
load sst_19822025.mat
[MHW,smclim,m90,mhw_ts]=detect(sst_full,datenum(1982,1,1):datenum(2025,12,31),...
    datenum(1995,1,1),datenum(2024,12,31),...
    datenum(1998,1,1),datenum(2024,12,31),'Threshold',0.9);

%% 按季节分组，逐格计算事件异常
mhw = MHW{:,:};
season = [3 4 5;6 7 8;9 10 11;12 1 2];
for seasonal=1:size(season,1)
    loc_plot = MHWs_Season_judge(mhw,season(seasonal,:));
    mhw_season = mhw(loc_plot,:);

    % 事件表第 8、9 列为格点索引。
    loc_full=unique(mhw_season(:,8:9),'rows');

    VIbar = nan(size(Ibar,1),size(Ibar,2));
    SigMask  = nan(size(Ibar,1),size(Ibar,2));

    MHW_Ibar = nan(size(Ibar,1),size(Ibar,2));
    Clim_Ibar = nan(size(Ibar,1),size(Ibar,2));

    for m=1:size(loc_full,1)
        loc_here=loc_full(m,:);
        mhw_here = mhw_season(mhw_season(:,8)==loc_here(1) & mhw_season(:,9)==loc_here(2),:);
        period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'),datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

        vibar =nan(size(period_mhw,1),1);

        mhw_Ibar = nan(size(period_mhw,1),1);
        clim_Ibar = nan(size(period_mhw,1),1);

        for loc = 1:size(period_mhw,1)
            mhw_time = period_mhw(loc,1):period_mhw(loc,2);

            mhw_ibar = squeeze(Ibar(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_ibar = squeeze(mIbar(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            % 每场热浪只对事件内有观测的日期求平均。
            vibar(loc) = nanmean(mhw_ibar-clim_ibar);

            mhw_Ibar(loc) = nanmean(mhw_ibar);
            clim_Ibar(loc) = nanmean(clim_ibar);
        end

        % 同一格点的各次有效事件等权平均。
        VIbar(loc_here(1),loc_here(2)) = nanmean(vibar);
        MHW_Ibar(loc_here(1),loc_here(2)) = nanmean(mhw_Ibar);
        Clim_Ibar(loc_here(1),loc_here(2)) = nanmean(clim_Ibar);

        if sum(~isnan(vibar)) > 1
            % 以各次事件的异常为样本，检验均值是否为零。
            [h,p] = ttest(vibar,0,'Alpha',0.05);
            if h==1
                SigMask(loc_here(1),loc_here(2)) = 1;
            else
                SigMask(loc_here(1),loc_here(2)) = 0;
            end
        end
    end

    MHWs_Ibar_val_Season{seasonal} = VIbar;
    SigMask_Season{seasonal} = SigMask;
    MHWs_Ibar_Season{seasonal} = MHW_Ibar;
    Clim_Ibar_Season{seasonal} = Clim_Ibar;

end

%% 春季
figure('Position',[100,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Ibar_val_Season{1}',100,'linestyle','none');
shading flat
hold on
contour_levels = -7:3:7;
m_contour(Lon,Lat,MHWs_Ibar_val_Season{1}',contour_levels,'LineColor','k','LineWidth',0.8);
hold on
[i,j] = find(SigMask_Season{1}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_l('patch',[0.8 0.8 0.8],'linewidth',1.5,'Edgecolor','k');
m_grid('linestyle','none','linewidth',2,'fontsize',22,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(405,14));
caxis([-6, 6]);
cb=colorbar('southoutside');
set(cb,'linewidth',2,'fontsize',18,'color','k','fontname','times');
set(get(cb,'ylabel'),'string','Mol photons m^{-2}d^{-1}','FontSize',20,'FontName','Times New Roman');
drawnow
pos = cb.Position;
for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);
    annotation('line', [x x],[pos(2) pos(2)+pos(4)],'Color','k','LineWidth',0.8);
end

%% 夏季
figure('Position',[100,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Ibar_val_Season{2}',100,'linestyle','none');
shading flat
hold on
contour_levels = -7:3:7;
m_contour(Lon,Lat,MHWs_Ibar_val_Season{2}',contour_levels,'LineColor','k','LineWidth',0.8);
hold on
[i,j] = find(SigMask_Season{2}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_l('patch',[0.8 0.8 0.8],'linewidth',1.5,'edgecolor','k');
m_grid('linestyle','none','linewidth',2,'fontsize',22,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(405,14));
caxis([-6, 6]);
cb=colorbar('southoutside');
set(cb,'linewidth',2,'fontsize',18,'color','k','fontname','times');
set(get(cb,'ylabel'),'string','Mol photons m^{-2}d^{-1}','FontSize',20,'FontName','Times New Roman');
drawnow
pos = cb.Position;
for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);
    annotation('line',[x x],[pos(2) pos(2)+pos(4)],'Color','k','LineWidth',0.8);
end
hold on
lon_box = [107.5 113.5 113.5 107.5 107.5];
lat_box = [8.5   8.5   13.5   13.5   8.5];
m_line(lon_box, lat_box, 'color','red','linewidth',2);

%% 秋季
figure('Position',[100,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Ibar_val_Season{3}',100,'linestyle','none');
shading flat
hold on
contour_levels = -7:3:7;
m_contour(Lon,Lat,MHWs_Ibar_val_Season{3}',contour_levels,'LineColor','k','LineWidth',0.8);
hold on
[i,j] = find(SigMask_Season{3}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_l('patch',[0.8 0.8 0.8],'linewidth',1.5,'edgecolor','k');
m_grid('linestyle','none','linewidth',2,'fontsize',22,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(405,14));
caxis([-6, 6]);
cb=colorbar('southoutside');
set(cb,'linewidth',2,'fontsize',18,'color','k','fontname','times');
set(get(cb,'ylabel'),'string','Mol photons m^{-2}d^{-1}','FontSize',20,'FontName','Times New Roman');
drawnow
pos = cb.Position;
for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);
    annotation('line',[x x],[pos(2) pos(2)+pos(4)],'Color','k','LineWidth',0.8);
end

%% 冬季
figure('Position',[100,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Ibar_val_Season{4}',100,'linestyle','none');
shading flat
hold on
contour_levels = -7:3:7;
m_contour(Lon,Lat,MHWs_Ibar_val_Season{4}',contour_levels,'LineColor','k','LineWidth',0.8);
hold on
[i,j] = find(SigMask_Season{4}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_l('patch',[0.8 0.8 0.8],'linewidth',1.5,'edgecolor','k');
m_grid('linestyle','none','linewidth',2,'fontsize',22,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(405,14));
caxis([-6, 6]);
cb=colorbar('southoutside');
set(cb,'linewidth',2,'fontsize',18,'color','k','fontname','times');
set(get(cb,'ylabel'),'string','Mol photons m^{-2}d^{-1}','FontSize',20,'FontName','Times New Roman');
drawnow
pos = cb.Position;
for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);
    annotation('line',[x x],[pos(2) pos(2)+pos(4)],'Color','k','LineWidth',0.8);
end
hold on
lon_box = [117   121    121 117  117];
lat_box = [16.5  16.5   21  21  16.5];
m_line(lon_box, lat_box, 'color','k','linewidth',2);

%% 夏季上升流区
lon1_min = 109; lon1_max = 111;
lat1_min = 10;   lat1_max = 12;
ix1 = find(Lon >= lon1_min & Lon <= lon1_max);
iy1 = find(Lat >= lat1_min & Lat <= lat1_max);
MHW_A_region2 = MHWs_Ibar_Season{2}(ix1, iy1);
MHW_A_region2 = MHW_A_region2(:);
MHW_A_region2 = MHW_A_region2(~isnan(MHW_A_region2));
Clim_A_region2 = Clim_Ibar_Season{2}(ix1, iy1);
Clim_A_region2 = Clim_A_region2(:);
Clim_A_region2 = Clim_A_region2(~isnan(Clim_A_region2));

%% 冬季上升流区
lon2_min = 118.5;   lon2_max = 121;
lat2_min = 18;  lat2_max = 20;
ix2 = find(Lon >= lon2_min & Lon <= lon2_max);
iy2 = find(Lat >= lat2_min & Lat <= lat2_max);
MHW_B_region4 = MHWs_Ibar_Season{4}(ix2, iy2);
MHW_B_region4 = MHW_B_region4(:);
MHW_B_region4 = MHW_B_region4(~isnan(MHW_B_region4));
Clim_B_region4 = Clim_Ibar_Season{4}(ix2, iy2);
Clim_B_region4 = Clim_B_region4(:);
Clim_B_region4 = Clim_B_region4(~isnan(Clim_B_region4));
