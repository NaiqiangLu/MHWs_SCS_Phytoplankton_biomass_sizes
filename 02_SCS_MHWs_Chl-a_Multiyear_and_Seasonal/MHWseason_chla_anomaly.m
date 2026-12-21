%% 各季热浪期间的 Chl-a 异常
clear;clc;close all;

load Chla_19982024_interp025.mat
chla_full(chla_full< 0)=nan;
Chla = permute(chla_full,[2 1 3]);

load Chla_clim.mat
climchla=permute(climchla,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mChla=squeeze(climchla(:,:,loc_plot));

%% 根据逐日 SST 识别热浪
load sst_19822025.mat
tic
[MHW,smclim,m90,mhw_ts]=detect(sst_full,datenum(1982,1,1):datenum(2025,12,31),...
    datenum(1995,1,1),datenum(2024,12,31),...
    datenum(1998,1,1),datenum(2024,12,31),'Threshold',0.9);
toc

%% 按季节分组，逐格计算事件异常
mhw = MHW{:,:};
season = [3 4 5;6 7 8;9 10 11;12 1 2];
tic

for seasonal=1:size(season,1)
    loc_plot =MHWs_Season_judge(mhw,season(seasonal,:));
    mhw_season = mhw(loc_plot,:);

    % 事件表第 8、9 列为格点索引。
    loc_full=unique(mhw_season(:,8:9),'rows');

    RChla=nan(size(Chla,1),size(Chla,2));
    % VChla = nan(size(Chla,1),size(Chla,2));
    % SigMask_val  = nan(size(Chla,1),size(Chla,2));
    SigMask_per  = nan(size(Chla,1),size(Chla,2));
    for m=1:size(loc_full,1)
        loc_here=loc_full(m,:);
        mhw_here = mhw_season(mhw_season(:,8)==loc_here(1) & mhw_season(:,9)==loc_here(2),:);
        period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'),...
            datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

        % vchla = nan(size(period_mhw,1),1);
        rchla = nan(size(period_mhw,1),1);
        for loc = 1:size(period_mhw,1)
            mhw_time = period_mhw(loc,1):period_mhw(loc,2);

            mhw_chla = squeeze(Chla(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_chla = squeeze(mChla(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));
            mhw_chla(mhw_chla< 0) = NaN;
            clim_chla(clim_chla< 0) = NaN;

            % 先算逐日相对异常（%），再取事件期间的平均值。
            rchla(loc) = nanmean(((mhw_chla-clim_chla)./clim_chla).*100);

            % vchla(loc) = nanmean(log10(mhw_chla)-log10(clim_chla));
        end

        % VChla(loc_here(1),loc_here(2)) = nanmean(vchla);

        % 同一格点的各次有效事件等权平均。
        RChla(loc_here(1),loc_here(2)) = nanmean(rchla);

        %1 t-test value
        % if sum(~isnan(vchla)) > 1
        %     [h,p] = ttest(vchla,0,'Alpha',0.05);
        %     if h==1
        %         SigMask_val(loc_here(1),loc_here(2)) = 1;
        %     else
        %         SigMask_val(loc_here(1),loc_here(2)) = 0;
        %     end
        % end

        %2 t-test percentage
        if sum(~isnan(rchla)) > 1
            % 以各次事件的异常为样本，检验均值是否为零。
            [h,p] = ttest(rchla,0,'Alpha',0.05);
            if h==1
                SigMask_per(loc_here(1),loc_here(2)) = 1;
            else
                SigMask_per(loc_here(1),loc_here(2)) = 0;
            end
        end

    end

    % MHWs_Chlaval_Season{ss} = VChla;
    MHWs_Chlaper_Season{seasonal} = RChla;

    % SigMask_val_Season{ss} = SigMask_val;
    SigMask_per_Season{seasonal} = SigMask_per;

end
toc

%% 绝对异常
% tic
% figure('Position',[200, 200 ,1000,900],'Color', 'w');
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon,Lat,MHWs_Chlaval_Season{1}',80,'linestyle','none');
% hold on;
% [i,j] = find(SigMask_val_Season{1}==1);
% m_scatter(Lon(i),Lat(j),2,'k','filled');
% m_gshhs_i('linewidth',1.5,'color','k');
% m_gshhs_i('patch',[.7 .7 .7]);
% m_grid('linestyle','none','linewidth',2,'fontsize',16,...
%     'xtick',[106:5:123],'ytick',[0:5:25],'fontname','times');
% colormap(nclCM(236,16));
% caxis([-0.3,0.3]);
% cb=colorbar;
% set(cb,'YTick',-0.3:0.1:0.3);
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','log_{10}mg m^{-3}','FontSize',28,'FontName','Times New Roman');
% figure('Position',[200, 200 ,1000,900],'Color', 'w');
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon,Lat,MHWs_Chlaval_Season{2}',80,'linestyle','none');
% hold on
% [i,j] = find(SigMask_val_Season{2}==1);
% m_scatter(Lon(i),Lat(j),2,'k','filled');
% m_gshhs_i('linewidth',1.5,'color','k');
% m_gshhs_i('patch',[.7 .7 .7]);
% m_grid('linestyle','none','linewidth',2,'fontsize',16,...
%     'xtick',[106:5:123],'ytick',[0:5:25],'fontname','times');
% colormap(nclCM(236,16));
% caxis([-0.3,0.3]);
% cb=colorbar;
% set(cb,'YTick',-0.3:0.1:0.3);
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','log_{10}mg m^{-3}','FontSize',28,'FontName','Times New Roman');
% hold on
% lon_box = [107.5 113.5 113.5 107.5 107.5];
% lat_box = [8.5   8.5   13.5   13.5   8.5];
% m_line(lon_box, lat_box, 'color','red','linewidth',1.5);
% figure('Position',[200, 200 ,1000,900],'Color', 'w');
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon,Lat,MHWs_Chlaval_Season{3}',80,'linestyle','none');
% hold on
% [i,j] = find(SigMask_val_Season{3}==1);
% m_scatter(Lon(i),Lat(j),2,'k','filled');
% m_gshhs_i('linewidth',1.5,'color','k');
% m_gshhs_i('patch',[.7 .7 .7]);
% m_grid('linestyle','none','linewidth',2,'fontsize',16,...
%     'xtick',[106:5:123],'ytick',[0:5:25],'fontname','times');
% colormap(nclCM(236,16));
% caxis([-0.3,0.3]);
% cb=colorbar;
% set(cb,'YTick',-0.3:0.1:0.3);
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','log_{10}mg m^{-3}','FontSize',28,'FontName','Times New Roman');
% figure('Position',[200, 200 ,1000,900],'Color', 'w');
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon,Lat,MHWs_Chlaval_Season{4}',80,'linestyle','none');
% hold on
% [i,j] = find(SigMask_val_Season{4}==1);
% m_scatter(Lon(i),Lat(j),2,'k','filled');
% m_gshhs_i('linewidth',1.5,'color','k');
% m_gshhs_i('patch',[.7 .7 .7]);
% m_grid('linestyle','none','linewidth',2,'fontsize',16,...
%     'xtick',[106:5:123],'ytick',[0:5:25],'fontname','times');
% colormap(nclCM(236,16));
% caxis([-0.3,0.3]);
% cb=colorbar;
% set(cb,'YTick',-0.3:0.1:0.3);
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','log_{10}mg m^{-3}','FontSize',28,'FontName','Times New Roman');
% hold on
% lon_box = [117   121    121 117  117];
% lat_box = [16.5  16.5   21  21  16.5];
% m_line(lon_box, lat_box, 'color','k','linewidth',1.5);
% toc

%% 春季相对异常
tic
figure('Position',[200, 200 ,1000, 900],'Color', 'w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Chlaper_Season{1}',80,'linestyle','none');
hold on;
[i,j] = find(SigMask_per_Season{1}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50,50]);
% cb=colorbar("southoutside");
% set(cb,'YTick',-50:10:50);
% set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Chl-a anomaly (%)','FontSize',24,'FontName','Times New Roman');

%% 夏季相对异常
figure('Position',[200, 200 ,1000, 900],'Color', 'w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Chlaper_Season{2}',80,'linestyle','none');
hold on
[i,j] = find(SigMask_per_Season{2}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50,50]);
% cb=colorbar("southoutside");
% set(cb,'YTick',-50:10:50);
% set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Chl-a anomaly (%)','FontSize',24,'FontName','Times New Roman');
hold on
lon_box = [107.5 113.5 113.5 107.5 107.5];
lat_box = [8.5   8.5   13.5   13.5   8.5];
m_line(lon_box, lat_box, 'color','red','linewidth',2);

%% 秋季相对异常
figure('Position',[200, 200 ,1000, 900],'Color', 'w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Chlaper_Season{3}',80,'linestyle','none');
hold on
[i,j] = find(SigMask_per_Season{3}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50, 50]);
% cb=colorbar("southoutside");
% set(cb,'YTick',-50:10:50);
% set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Chl-a anomaly (%)','FontSize',24,'FontName','Times New Roman');

%% 冬季相对异常
figure('Position',[200, 200 ,1000, 900],'Color', 'w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Chlaper_Season{4}',80,'linestyle','none');
hold on
[i,j] = find(SigMask_per_Season{4}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50,50]);
cb=colorbar("eastoutside");
set(cb,'YTick',-50:10:50);
set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','Chl-a anomaly (%)','FontSize',26,'FontName','Times New Roman');
hold on
lon_box = [117   121   121  117  117];
lat_box = [16.5  16.5   21  21  16.5];
m_line(lon_box, lat_box, 'color','k','linewidth',2);

%% 提取上升流区数据
lon1_min = 109; lon1_max = 111;
lat1_min = 10;   lat1_max = 12;
ix1 = find(Lon >= lon1_min & Lon <= lon1_max);
iy1 = find(Lat >= lat1_min & Lat <= lat1_max);
A_region1 = MHWs_Chlaper_Season{1}(ix1, iy1);
A_region1 = A_region1(:);
A_region1 = A_region1(~isnan(A_region1));
A_region2 = MHWs_Chlaper_Season{2}(ix1, iy1);
A_region2 = A_region2(:);
A_region2 = A_region2(~isnan(A_region2));
A_region3 = MHWs_Chlaper_Season{3}(ix1, iy1);
A_region3 = A_region3(:);
A_region3 = A_region3(~isnan(A_region3));
A_region4 = MHWs_Chlaper_Season{4}(ix1, iy1);
A_region4 = A_region4(:);
A_region4 = A_region4(~isnan(A_region4));

lon2_min = 118.5;   lon2_max = 121;
lat2_min = 18;  lat2_max = 20;
ix2 = find(Lon >= lon2_min & Lon <= lon2_max);
iy2 = find(Lat >= lat2_min & Lat <= lat2_max);
B_region1 = MHWs_Chlaper_Season{1}(ix2, iy2);
B_region1 = B_region1(:);
B_region1 = B_region1(~isnan(B_region1));
B_region2 = MHWs_Chlaper_Season{2}(ix2, iy2);
B_region2 = B_region2(:);
B_region2 = B_region2(~isnan(B_region2));
B_region3 = MHWs_Chlaper_Season{3}(ix2, iy2);
B_region3 = B_region3(:);
B_region3 = B_region3(~isnan(B_region3));
B_region4 = MHWs_Chlaper_Season{4}(ix2, iy2);
B_region4 = B_region4(:);
B_region4 = B_region4(~isnan(B_region4));
