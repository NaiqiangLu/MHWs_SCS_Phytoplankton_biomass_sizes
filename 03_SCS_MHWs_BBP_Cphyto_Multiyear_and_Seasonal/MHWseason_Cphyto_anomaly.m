%% 各季热浪期间的 Cphyto 异常
clear;clc;close all

load Cphyto_025.mat
Cphyto(Cphyto< 0)=nan;
Cphyto = permute(Cphyto,[2 1 3]);

load climCphyto.mat
Cphyto_clim=permute(Cphyto_clim,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mCphyto=squeeze(Cphyto_clim(:,:,loc_plot));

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

    RCphyto = nan(size(Cphyto,1),size(Cphyto,2));
    VCphyto = nan(size(Cphyto,1),size(Cphyto,2));
    SigMask_val  = nan(size(Cphyto,1),size(Cphyto,2));

    for m=1:size(loc_full,1)
        loc_here=loc_full(m,:);
        mhw_here = mhw_season(mhw_season(:,8)==loc_here(1) & mhw_season(:,9)==loc_here(2),:);
        period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'),...
            datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

        vcphyto=nan(size(period_mhw,1),1);
        rcphyto=nan(size(period_mhw,1),1);
        for loc = 1:size(period_mhw,1)
            mhw_time = period_mhw(loc,1):period_mhw(loc,2);

            mhw_cphyto = squeeze(Cphyto(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_cphyto = squeeze(mCphyto(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));
            mhw_cphyto(mhw_cphyto< 0) = NaN;
            clim_cphyto(clim_cphyto< 0) = NaN;

            % 每场热浪只对事件内有观测的日期求平均。
            rcphyto(loc) = nanmean(((mhw_cphyto-clim_cphyto)./clim_cphyto)*100);

            vcphyto(loc) = nanmean(mhw_cphyto-clim_cphyto);
        end

        % 同一格点的各次有效事件等权平均。
        RCphyto(loc_here(1),loc_here(2)) = nanmean(rcphyto);

        VCphyto(loc_here(1),loc_here(2)) = nanmean(vcphyto);

        % if sum(~isnan(vcphyto)) > 1
        %     [h,p] = ttest(vcphyto,0,'Alpha',0.05);
        %     if h==1
        %         SigMask_val(loc_here(1),loc_here(2)) = 1;
        %     else
        %         SigMask_val(loc_here(1),loc_here(2)) = 0;
        %     end
        % end

        if sum(~isnan(rcphyto)) > 1
            % 以各次事件的异常为样本，检验均值是否为零。
            [h,p] = ttest(rcphyto,0,'Alpha',0.05);
            if h==1
                SigMask_per(loc_here(1),loc_here(2)) = 1;
            else
                SigMask_per(loc_here(1),loc_here(2)) = 0;
            end
        end

    end

    MHWs_Cphyto_val_Season{seasonal} = VCphyto;
    MHWs_Cphyto_per_Season{seasonal} = RCphyto;

    SigMaskval_Season{seasonal} = SigMask_val;
    SigMaskper_Season{seasonal} = SigMask_per;

end
toc

%% 绝对异常
% tic
% figure('Position',[200,200,900,800],'Color','w');
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon,Lat,MHWs_Cphyto_val_Season{1}',80,'linestyle','none');
% hold on;
% [i,j] = find(SigMaskval_Season{1}==1);
% m_scatter(Lon(i),Lat(j),3,'k','filled');
% m_gshhs_i('linewidth',1.5,'color','k');
% m_gshhs_i('patch',[.7 .7 .7]);
% m_grid('linestyle','none','linewidth',2,'fontsize',16,...
%     'xtick',[106:5:123],'ytick',[0:5:25],'fontname','times');
% colormap(mycols(3));
% caxis([-10,10]);
% cb=colorbar;
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Cphyto anomaly (mg m^{-3})','FontSize',20,'FontName','Times New Roman');
% figure('Position',[200,200,900,800],'Color','w');
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon,Lat,MHWs_Cphyto_val_Season{2}',80,'linestyle','none');
% hold on
% [i,j] = find(SigMaskval_Season{2}==1);
% m_scatter(Lon(i),Lat(j),3,'k','filled');
% m_gshhs_i('linewidth',1.5,'color','k');
% m_gshhs_i('patch',[.7 .7 .7]);
% m_grid('linestyle','none','linewidth',2,'fontsize',16,...
%     'xtick',[106:5:123],'ytick',[0:5:25],'fontname','times');
% colormap(mycols(3));
% caxis([-10,10]);
% cb=colorbar;
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Cphyto anomaly (mg m^{-3})','FontSize',20,'FontName','Times New Roman');
% figure('Position',[200,200,900,800],'Color','w');
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon,Lat,MHWs_Cphyto_val_Season{3}',80,'linestyle','none');
% hold on
% [i,j] = find(SigMaskval_Season{3}==1);
% m_scatter(Lon(i),Lat(j),3,'k','filled');
% m_gshhs_i('linewidth',1.5,'color','k');
% m_gshhs_i('patch',[.7 .7 .7]);
% m_grid('linestyle','none','linewidth',2,'fontsize',16,...
%     'xtick',[106:5:123],'ytick',[0:5:25],'fontname','times');
% colormap(mycols(3));
% caxis([-10,10]);
% cb=colorbar;
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Cphyto anomaly (mg m^{-3})','FontSize',20,'FontName','Times New Roman');
% figure('Position',[200,200,900,800],'Color','w');
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon,Lat,MHWs_Cphyto_val_Season{4}',80,'linestyle','none');
% hold on
% [i,j] = find(SigMaskval_Season{4}==1);
% m_scatter(Lon(i),Lat(j),3,'k','filled');
% m_gshhs_i('linewidth',1.5,'color','k');
% m_gshhs_i('patch',[.7 .7 .7]);
% m_grid('linestyle','none','linewidth',2,'fontsize',16,...
%     'xtick',[106:5:123],'ytick',[0:5:25],'fontname','times');
% colormap(mycols(3));
% caxis([-10,10]);
% cb=colorbar;
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Cphyto anomaly (mg m^{-3})','FontSize',20,'FontName','Times New Roman');
% toc

%% 春季相对异常
tic
figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Cphyto_per_Season{1}',100,'linestyle','none');
hold on;
[i,j] = find(SigMaskper_Season{1}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50,50]);
% cb=colorbar;
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Cphyto anomaly (%)','FontSize',24,'FontName','Times New Roman');

%% 夏季相对异常
figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Cphyto_per_Season{2}',100,'linestyle','none');
hold on
[i,j] = find(SigMaskper_Season{2}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50,50]);
% cb=colorbar;
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Cphyto anomaly (%)','FontSize',24,'FontName','Times New Roman');
hold on
lon_box = [107.5 113.5 113.5 107.5  107.5];
lat_box = [8.5   8.5    13.5   13.5  8.5];
m_line(lon_box, lat_box, 'color','red','linewidth',2);

%% 秋季相对异常
figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Cphyto_per_Season{3}',100,'linestyle','none');
hold on
[i,j] = find(SigMaskper_Season{3}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50,50]);
% cb=colorbar;
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
% set(get(cb,'ylabel'),'string','Cphyto anomaly (%)','FontSize',24,'FontName','Times New Roman');

%% 冬季相对异常
figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Cphyto_per_Season{4}',100,'linestyle','none');
hold on
[i,j] = find(SigMaskper_Season{4}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50,50]);
cb=colorbar("eastoutside");
set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','fontname','times','ytick',[-50:10:50]);
set(get(cb,'ylabel'),'string','Cphyto anomaly (%)','FontSize',26,'FontName','Times New Roman');
hold on
lon_box = [117   121   121  117  117];
lat_box = [16.5  16.5  21    21   16.5];
m_line(lon_box, lat_box, 'color','k','linewidth',2);

%% 提取上升流区数据
lon1_min = 109; lon1_max = 111;
lat1_min = 10;   lat1_max = 12;
ix1 = find(Lon >= lon1_min & Lon <= lon1_max);
iy1 = find(Lat >= lat1_min & Lat <= lat1_max);
A_region1 = MHWs_Cphyto_per_Season{1}(ix1, iy1);
A_region1 = A_region1(:);
A_region1 = A_region1(~isnan(A_region1));
A_region2 = MHWs_Cphyto_per_Season{2}(ix1, iy1);
A_region2 = A_region2(:);
A_region2 = A_region2(~isnan(A_region2));
A_region3 = MHWs_Cphyto_per_Season{3}(ix1, iy1);
A_region3 = A_region3(:);
A_region3 = A_region3(~isnan(A_region3));
A_region4 = MHWs_Cphyto_per_Season{4}(ix1, iy1);
A_region4 = A_region4(:);
A_region4 = A_region4(~isnan(A_region4));

lon2_min = 118.5;   lon2_max = 121;
lat2_min = 18;  lat2_max = 20;
ix2 = find(Lon >= lon2_min & Lon <= lon2_max);
iy2 = find(Lat >= lat2_min & Lat <= lat2_max);
B_region1 = MHWs_Cphyto_per_Season{1}(ix2, iy2);
B_region1 = B_region1(:);
B_region1 = B_region1(~isnan(B_region1));
B_region2 = MHWs_Cphyto_per_Season{2}(ix2, iy2);
B_region2 = B_region2(:);
B_region2 = B_region2(~isnan(B_region2));
B_region3 = MHWs_Cphyto_per_Season{3}(ix2, iy2);
B_region3 = B_region3(:);
B_region3 = B_region3(~isnan(B_region3));
B_region4 = MHWs_Cphyto_per_Season{4}(ix2, iy2);
B_region4 = B_region4(:);
B_region4 = B_region4(~isnan(B_region4));
