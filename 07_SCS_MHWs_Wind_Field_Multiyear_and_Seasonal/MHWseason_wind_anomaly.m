%% 各季热浪期间的海表风速及风矢量异常
clear;clc;close all

load CCMP_wind1998_2024.mat
load climWind_1998_2024.mat

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v = datevec(studytime);
period_unique = datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]= ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');

mWindS=squeeze(ws_clim(:,:,loc_plot));
mU = squeeze(u_clim(:,:,loc_plot));
mV = squeeze(v_clim(:,:,loc_plot));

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

    RWinds = nan(size(ws,1),size(ws,2));
    ValWinds = nan(size(ws,1),size(ws,2));
    UWinds = nan(size(ws,1),size(ws,2));
    VWinds = nan(size(ws,1),size(ws,2));
    SigMask  = nan(size(ws,1),size(ws,2));

    MHWWindSpeed = nan(size(ws,1),size(ws,2));
    ClimWindSpeed = nan(size(ws,1),size(ws,2));

    for m=1:size(loc_full,1)
        loc_here=loc_full(m,:);
        mhw_here = mhw_season(mhw_season(:,8)==loc_here(1) & mhw_season(:,9)==loc_here(2),:);
        period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'),...
            datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

        valwinds=nan(size(period_mhw,1),1);
        rwinds=nan(size(period_mhw,1),1);
        uwinds=nan(size(period_mhw,1),1);
        vwinds=nan(size(period_mhw,1),1);

        mhw_windspeed  = nan(size(period_mhw,1),1);
        clim_windspeed = nan(size(period_mhw,1),1);

        for loc = 1:size(period_mhw,1)
            mhw_time = period_mhw(loc,1):period_mhw(loc,2);

            mhw_ws = squeeze(ws(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_ws = squeeze(mWindS(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));
            mhw_ws(mhw_ws< 0) = NaN;
            clim_ws(clim_ws< 0) = NaN;

            % 分别计算事件期间东向和北向风分量的平均异常。
            mhw_windspeed(loc) = nanmean(mhw_ws);
            clim_windspeed(loc) = nanmean(clim_ws);

            mhw_u = squeeze(u(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_u = squeeze(mU(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            mhw_v = squeeze(v(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_v = squeeze(mV(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            uwinds(loc) = nanmean(mhw_u - clim_u);
            vwinds(loc) = nanmean(mhw_v - clim_v);

            % uwinds(loc) = nanmean(mhw_u);
            % vwinds(loc) = nanmean(mhw_v);

            rwinds(loc) = nanmean(((mhw_ws-clim_ws)./clim_ws)*100);

            valwinds(loc) = nanmean(mhw_ws-clim_ws);
        end

        % 同一格点的各次有效事件等权平均。
        RWinds(loc_here(1),loc_here(2)) = nanmean(rwinds);
        ValWinds(loc_here(1),loc_here(2)) = nanmean(valwinds);

        UWinds(loc_here(1),loc_here(2)) = nanmean(uwinds);
        VWinds(loc_here(1),loc_here(2)) = nanmean(vwinds);

        MHWWindSpeed(loc_here(1),loc_here(2)) = nanmean(mhw_windspeed);
        ClimWindSpeed(loc_here(1),loc_here(2)) = nanmean(clim_windspeed);

        if sum(~isnan(vwinds)) > 1
            % 以各次事件的异常为样本，检验均值是否为零。
            [h,p] = ttest(vwinds,0,'Alpha',0.05);
            if h==1
                SigMask(loc_here(1),loc_here(2)) = 1;
            else
                SigMask(loc_here(1),loc_here(2)) = 0;
            end
        end

    end

    MHWs_WindS_val_Season{seasonal} = ValWinds;
    MHWs_WindS_per_Season{seasonal} = RWinds;

    MHWs_U_Season{seasonal} = UWinds;
    MHWs_V_Season{seasonal} = VWinds;

    SigMask_Season{seasonal} = SigMask;

    MHWs_WindSpeed_Season{seasonal} = MHWWindSpeed;
    Clim_WindSpeed_Season{seasonal} = ClimWindSpeed;

end
toc

%% 春季
[Lon2, Lat2] = meshgrid(Lon, Lat);

figure('Position',[200,200,900,800],'Resize','on','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_WindS_val_Season{1}',50,'linestyle','none');

hold on
skip = 4;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    MHWs_U_Season{1}(1:skip:end,1:skip:end)', ...
    MHWs_V_Season{1}(1:skip:end,1:skip:end)', ...
    'k','linewidth',1.5);

hold on;
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(325,14));
caxis([-3.5,3.5]);
cb=colorbar;
set(cb,'location','southoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','Windspeed anomaly (m/s)','FontSize',18,'FontName','Times New Roman');

%% 夏季
figure('Position',[200,200,900,800],'Resize','on','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_WindS_val_Season{2}',50,'linestyle','none');

hold on
skip = 4;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    MHWs_U_Season{2}(1:skip:end,1:skip:end)', ...
    MHWs_V_Season{2}(1:skip:end,1:skip:end)', ...
    'k','linewidth',1.5);

hold on
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(325,14));
caxis([-3.5,3.5]);
cb=colorbar;
set(cb,'location','southoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','Windspeed anomaly (m/s)','FontSize',18,'FontName','Times New Roman');
hold on
lon_box = [107.5 113.5 113.5 107.5 107.5];
lat_box = [8.5   8.5   13.5   13.5   8.5];
m_line(lon_box, lat_box, 'color','red','linewidth',1.5);

%% 秋季
figure('Position',[200,200,900,800],'Resize','on','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_WindS_val_Season{3}',50,'linestyle','none');

hold on
skip = 4;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    MHWs_U_Season{3}(1:skip:end,1:skip:end)', ...
    MHWs_V_Season{3}(1:skip:end,1:skip:end)', ...
    'k','linewidth',1.5);

hold on
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(325,14));
caxis([-3.5,3.5]);
cb=colorbar;
set(cb,'location','southoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','Windspeed anomaly (m/s)','FontSize',18,'FontName','Times New Roman');

%% 冬季
figure('Position',[200,200,900,800],'Resize','on','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon,Lat,MHWs_WindS_val_Season{4}',50,'linestyle','none');

hold on
skip = 4;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    MHWs_U_Season{4}(1:skip:end,1:skip:end)', ...
    MHWs_V_Season{4}(1:skip:end,1:skip:end)', ...
    'k','linewidth',1.5);

hold on
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(325,14));
caxis([-3.5,3.5]);
cb=colorbar;
set(cb,'location','southoutside','linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','Windspeed anomaly (m/s)','FontSize',18,'FontName','Times New Roman');
hold on
lon_box = [117   121    121 117  117];
lat_box = [16.5  16.5   21  21  16.5];
m_line(lon_box, lat_box, 'color','k','linewidth',1.5);

%% 夏季上升流区
lon1_min = 109; lon1_max = 111;
lat1_min = 10;   lat1_max = 12;
ix1 = find(Lon >= lon1_min & Lon <= lon1_max);
iy1 = find(Lat >= lat1_min & Lat <= lat1_max);

MHW_A_region2 = MHWs_WindSpeed_Season{2}(ix1, iy1);
MHW_A_region2 = MHW_A_region2(:);
MHW_A_region2 = MHW_A_region2(~isnan(MHW_A_region2));
Clim_A_region2 =Clim_WindSpeed_Season{2}(ix1, iy1);
Clim_A_region2 = Clim_A_region2(:);
Clim_A_region2 = Clim_A_region2(~isnan(Clim_A_region2));

%% 冬季上升流区
lon2_min = 118.5;   lon2_max = 121;
lat2_min = 18;  lat2_max = 20;
ix2 = find(Lon >= lon2_min & Lon <= lon2_max);
iy2 = find(Lat >= lat2_min & Lat <= lat2_max);

MHW_B_region4 = MHWs_WindSpeed_Season{4}(ix2, iy2);
MHW_B_region4 = MHW_B_region4(:);
MHW_B_region4 = MHW_B_region4(~isnan(MHW_B_region4));
Clim_B_region4 = Clim_WindSpeed_Season{4}(ix2, iy2);
Clim_B_region4 = Clim_B_region4(:);
Clim_B_region4 = Clim_B_region4(~isnan(Clim_B_region4));
