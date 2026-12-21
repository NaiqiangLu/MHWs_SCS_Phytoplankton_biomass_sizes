%% 各季热浪期间的净热通量和降水量异常
clear;clc;close all;

load Qnet_interp025_1998_2024.mat
Qnet = permute(Qnet,[2 1 3]);
load Clim_Qnet_SSR_STR_SLHF_SSHF.mat
Qnet_clim=permute(Qnet_clim,[2,1,3]);

load Rain_19982024_interp025.mat
load Clim_precipitation.mat
Rain_sum = permute(Rain,[2,1,3]);
Precip_clim=permute(Precip_clim,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');

mQnet=squeeze(Qnet_clim(:,:,loc_plot));
mPrecip=squeeze(Precip_clim(:,:,loc_plot));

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
    loc_plot = MHWs_Season_judge(mhw,season(seasonal,:));
    mhw_season = mhw(loc_plot,:);

    % 事件表第 8、9 列为格点索引。
    loc_full=unique(mhw_season(:,8:9),'rows');

    VQnet = nan(size(Qnet,1),size(Qnet,2));
    VPrecip = nan(size(Rain_sum,1),size(Rain_sum,2));
    SigMask  = nan(size(Qnet,1),size(Qnet,2));
    for m=1:size(loc_full,1)
        loc_here=loc_full(m,:);
        mhw_here = mhw_season(mhw_season(:,8)==loc_here(1) & mhw_season(:,9)==loc_here(2),:);
        period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'),...
            datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

        vqnet =nan(size(period_mhw,1),1);
        vprecip = nan(size(period_mhw,1),1);

        for loc = 1:size(period_mhw,1)
            mhw_time = period_mhw(loc,1):period_mhw(loc,2);

            mhw_qnet = squeeze(Qnet(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_qnet = squeeze(mQnet(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            % 每场热浪只对事件内有观测的日期求平均。
            vqnet(loc) = nanmean(mhw_qnet-clim_qnet);

            mhw_precip = squeeze(Rain_sum(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_precip = squeeze(mPrecip(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            vprecip(loc) = nanmean(mhw_precip-clim_precip);

        end

        % 同一格点的各次有效事件等权平均。
        VQnet(loc_here(1),loc_here(2)) = nanmean(vqnet);
        VPrecip(loc_here(1),loc_here(2)) = nanmean(vprecip);

        if sum(~isnan(vqnet)) > 1
            % 以各次事件的异常为样本，检验均值是否为零。
            [h,p] = ttest(vqnet,0,'Alpha',0.05);
            if h==1
                SigMask(loc_here(1),loc_here(2)) = 1;
            else
                SigMask(loc_here(1),loc_here(2)) = 0;
            end
        end

    end

    MHWs_Qnet_Season{seasonal} = VQnet;
    MHWs_Precipval_Season{seasonal} = VPrecip;

    SigMask_Season{seasonal} = SigMask;

end
toc

%% 春季
figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Qnet_Season{1}',50,'linestyle','none');
shading flat

hold on
Rain_sum = MHWs_Precipval_Season{1}';
neg_levels = -6:2:-1;
pos_levels = 1:2:6;
m_contour(Lon,Lat,Rain_sum,...
    neg_levels,...
    'LineColor',[0.25 0.25 0.25],...
    'LineStyle','--',...
    'LineWidth',1.5);
hold on
m_contour(Lon,Lat,Rain_sum,...
    pos_levels,...
    'LineColor',[0 0.45 0],...
    'LineStyle','-',...
    'LineWidth',1.3);
% hold on
% m_contour(Lon,Lat,Rain_sum,...
%     [0 0],...
%     'LineColor','k',...
%     'LineWidth',1.5);

hold on
[i,j] = find(SigMask_Season{1}==1);
m_scatter(Lon(i),Lat(j),1.5,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25]);
colormap(nclCM(130,14));
caxis([-60, 60]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','ytick',[-60:30:60]);
set(get(cb,'ylabel'),'string','Qnet (W m^{-2})','FontSize',18,'FontName','Times New Roman');
drawnow
pos = cb.Position;
for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);

    annotation('line',...
        [x x],...
        [pos(2) pos(2)+pos(4)],...
        'Color','k',...
        'LineWidth',0.8);
end

%% 夏季
figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Qnet_Season{2}',50,'linestyle','none');
shading flat

hold on
Rain_sum = MHWs_Precipval_Season{2}';
neg_levels = -6:2:-1;
pos_levels = 1:2:6;
m_contour(Lon,Lat,Rain_sum,...
    neg_levels,...
    'LineColor',[0.25 0.25 0.25],...
    'LineStyle','--',...
    'LineWidth',1.5);
hold on
m_contour(Lon,Lat,Rain_sum,...
    pos_levels,...
    'LineColor',[0 0.45 0],...
    'LineStyle','-',...
    'LineWidth',1.3);
% hold on
% m_contour(Lon,Lat,Rain_sum,...
%     [0 0],...
%     'LineColor','k',...
%     'LineWidth',1.5);

hold on
[i,j] = find(SigMask_Season{2}==1);
m_scatter(Lon(i),Lat(j),1.5,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25]);
colormap(nclCM(130,14));
caxis([-60, 60]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','ytick',[-60:30:60]);
set(get(cb,'ylabel'),'string','Qnet (W m^{-2})','FontSize',18,'FontName','Times New Roman');
drawnow
pos = cb.Position;
for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);

    annotation('line',...
        [x x],...
        [pos(2) pos(2)+pos(4)],...
        'Color','k',...
        'LineWidth',0.8);
end

%% 秋季
figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Qnet_Season{3}',50,'linestyle','none');
shading flat

hold on
Rain_sum = MHWs_Precipval_Season{2}';
neg_levels = -6:2:-1;
pos_levels = 1:2:6;
m_contour(Lon,Lat,Rain_sum,...
    neg_levels,...
    'LineColor',[0.25 0.25 0.25],...
    'LineStyle','--',...
    'LineWidth',1.5);
hold on
m_contour(Lon,Lat,Rain_sum,...
    pos_levels,...
    'LineColor',[0 0.45 0],...
    'LineStyle','-',...
    'LineWidth',1.3);

hold on
[i,j] = find(SigMask_Season{3}==1);
m_scatter(Lon(i),Lat(j),1.5,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25]);
colormap(nclCM(130,14));
caxis([-60, 60]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','ytick',[-60:30:60]);
set(get(cb,'ylabel'),'string','Qnet (W m^{-2})','FontSize',18,'FontName','Times New Roman');
drawnow
pos = cb.Position;
for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);

    annotation('line',...
        [x x],...
        [pos(2) pos(2)+pos(4)],...
        'Color','k',...
        'LineWidth',0.8);
end

%% 冬季
figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_Qnet_Season{4}',50,'linestyle','none');
shading flat

hold on
Rain_sum = MHWs_Precipval_Season{2}';
neg_levels = -6:2:-1;
pos_levels = 1:2:6;
m_contour(Lon,Lat,Rain_sum,...
    neg_levels,...
    'LineColor',[0.25 0.25 0.25],...
    'LineStyle','--',...
    'LineWidth',1.5);
hold on
m_contour(Lon,Lat,Rain_sum,...
    pos_levels,...
    'LineColor',[0 0.45 0],...
    'LineStyle','-',...
    'LineWidth',1.3);

hold on
[i,j] = find(SigMask_Season{4}==1);
m_scatter(Lon(i),Lat(j),1.5,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25]);
colormap(nclCM(130,14));
caxis([-60, 60]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',18,'edgecolor','k','ytick',[-60:30:60]);
set(get(cb,'ylabel'),'string','Qnet (W m^{-2})','FontSize',18,'FontName','Times New Roman');
drawnow
pos = cb.Position;
for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);

    annotation('line',...
        [x x],...
        [pos(2) pos(2)+pos(4)],...
        'Color','k',...
        'LineWidth',0.8);
end

%% 提取上升流区数据
lon1_min = 109; lon1_max = 111;
lat1_min = 10;   lat1_max = 12;
ix1 = find(Lon >= lon1_min & Lon <= lon1_max);
iy1 = find(Lat >= lat1_min & Lat <= lat1_max);
A_region1 = MHWs_Qnet_Season{1}(ix1, iy1);
A_region1 = A_region1(:);
A_region1 = A_region1(~isnan(A_region1));
A_region2 = MHWs_Qnet_Season{2}(ix1, iy1);
A_region2 = A_region2(:);
A_region2 = A_region2(~isnan(A_region2));
A_region3 = MHWs_Qnet_Season{3}(ix1, iy1);
A_region3 = A_region3(:);
A_region3 = A_region3(~isnan(A_region3));
A_region4 = MHWs_Qnet_Season{4}(ix1, iy1);
A_region4 = A_region4(:);
A_region4 = A_region4(~isnan(A_region4));

lon2_min = 118.5;   lon2_max = 121;
lat2_min = 18;  lat2_max = 20;
ix2 = find(Lon >= lon2_min & Lon <= lon2_max);
iy2 = find(Lat >= lat2_min & Lat <= lat2_max);
B_region1 = MHWs_Qnet_Season{1}(ix2, iy2);
B_region1 = B_region1(:);
B_region1 = B_region1(~isnan(B_region1));
B_region2 = MHWs_Qnet_Season{2}(ix2, iy2);
B_region2 = B_region2(:);
B_region2 = B_region2(~isnan(B_region2));
B_region3 = MHWs_Qnet_Season{3}(ix2, iy2);
B_region3 = B_region3(:);
B_region3 = B_region3(~isnan(B_region3));
B_region4 = MHWs_Qnet_Season{4}(ix2, iy2);
B_region4 = B_region4(:);
B_region4 = B_region4(~isnan(B_region4));
