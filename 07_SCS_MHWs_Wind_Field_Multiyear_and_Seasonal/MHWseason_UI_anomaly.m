%% 各季热浪期间的上升流指数异常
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

%% 按季节分组，逐格计算事件异常
tic
mhw = MHW{:,:};
season = [3 4 5;6 7 8;9 10 11;12 1 2];

for seasonal=1:size(season,1)
    loc_plot = MHWs_Season_judge(mhw,season(seasonal,:));
    mhw_season = mhw(loc_plot,:);

    % 事件表第 8、9 列为格点索引。
    loc_full=unique(mhw_season(:,8:9),'rows');

    VUI_VN = nan(size(UI_VN,1),size(UI_VN,2));
    VUI_LZ = nan(size(UI_VN,1),size(UI_LZ,2));
    SigMaskUI_VN  = nan(size(UI_VN,1),size(UI_VN,2));
    SigMaskUI_LZ  = nan(size(UI_LZ,1),size(UI_LZ,2));
    UWinds = nan(size(ws,1),size(ws,2));
    VWinds = nan(size(ws,1),size(ws,2));

    MHW_UI_VN = nan(size(UI_VN,1),size(UI_VN,2));
    Clim_UI_VN = nan(size(UI_VN,1),size(UI_VN,2));
    MHW_UI_LZ = nan(size(UI_LZ,1),size(UI_LZ,2));
    Clim_UI_LZ = nan(size(UI_LZ,1),size(UI_LZ,2));

    for m=1:size(loc_full,1)
        loc_here=loc_full(m,:);
        mhw_here = mhw_season(mhw_season(:,8)==loc_here(1) & mhw_season(:,9)==loc_here(2),:);
        period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'),...
            datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

        vui_vn =nan(size(period_mhw,1),1);
        vui_lz =nan(size(period_mhw,1),1);
        uwinds=nan(size(period_mhw,1),1);
        vwinds=nan(size(period_mhw,1),1);

        mhw_ui_VN  = nan(size(period_mhw,1),1);
        clim_ui_VN = nan(size(period_mhw,1),1);
        mhw_ui_LZ = nan(size(period_mhw,1),1);
        clim_ui_LZ = nan(size(period_mhw,1),1);

        for loc = 1:size(period_mhw,1)
            mhw_time = period_mhw(loc,1):period_mhw(loc,2);

            mhw_ui_vn = squeeze(UI_VN(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_ui_vn = squeeze(mUI_VN(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            mhw_ui_lz = squeeze(UI_LZ(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

            clim_ui_lz = squeeze(mUI_LZ(loc_here(1),loc_here(2),...
                mhw_time-datenum(1998,1,1)+1));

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

            vui_vn(loc) = nanmean(mhw_ui_vn-clim_ui_vn);

            vui_lz(loc) = nanmean(mhw_ui_lz-clim_ui_lz);

            mhw_ui_VN(loc) = nanmean(mhw_ui_vn);
            mhw_ui_LZ(loc) = nanmean(mhw_ui_lz);
            clim_ui_VN(loc) = nanmean(clim_ui_vn);
            clim_ui_LZ(loc) = nanmean(clim_ui_lz);

        end

        % 同一格点的各次有效事件等权平均。
        VUI_VN(loc_here(1),loc_here(2)) = nanmean(vui_vn);
        VUI_LZ(loc_here(1),loc_here(2)) = nanmean(vui_lz);

        UWinds(loc_here(1),loc_here(2)) = nanmean(uwinds);
        VWinds(loc_here(1),loc_here(2)) = nanmean(vwinds);

        MHW_UI_VN(loc_here(1),loc_here(2)) = nanmean(mhw_ui_VN);
        Clim_UI_VN(loc_here(1),loc_here(2)) = nanmean(clim_ui_VN);

        MHW_UI_LZ(loc_here(1),loc_here(2)) = nanmean(mhw_ui_LZ);
        Clim_UI_LZ(loc_here(1),loc_here(2)) = nanmean(clim_ui_LZ);

        if sum(~isnan(vui_vn)) > 1
            % 以各次事件的异常为样本，检验均值是否为零。
            [h,p] = ttest(vui_vn,0,'Alpha',0.05);
            if h==1
                SigMaskUI_VN(loc_here(1),loc_here(2)) = 1;
            else
                SigMaskUI_VN(loc_here(1),loc_here(2)) = 0;
            end
        end

        if sum(~isnan(vui_lz)) > 1
            [h,p] = ttest(vui_lz,0,'Alpha',0.05);
            if h==1
                SigMaskUI_LZ(loc_here(1),loc_here(2)) = 1;
            else
                SigMaskUI_LZ(loc_here(1),loc_here(2)) = 0;
            end
        end

    end

    MHWs_UI_VN_Season{seasonal} = VUI_VN;
    MHWs_UI_LZ_Season{seasonal} = VUI_LZ;

    SigMaskUI_VN_Season{seasonal} = SigMaskUI_VN;
    SigMaskUI_LZ_Season{seasonal} = SigMaskUI_LZ;

    MHWs_U_Season{seasonal} = UWinds;
    MHWs_V_Season{seasonal} = VWinds;

    MHW_ui_VN_Season{seasonal} = MHW_UI_VN;
    Clim_ui_VN_Season{seasonal} = Clim_UI_VN;
    MHW_ui_LZ_Season{seasonal} = MHW_UI_LZ;
    Clim_ui_LZ_Season{seasonal} = Clim_UI_LZ;

end
toc

for s = 1:4
    data = MHWs_UI_VN_Season{s};
    data(abs(data) > 5) = NaN;
    MHWs_UI_VN_Season{s} = data;
end

%% 越南近岸春季
tic
figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[2 25]);
m_contourf(Lon,Lat,MHWs_UI_VN_Season{1}',50,'linestyle','none');
shading interp
hold on
[i,j] = find(SigMaskUI_VN_Season{1}==1);
m_scatter(Lon(i),Lat(j),2,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[0.8 0.8 0.8]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(141,14));
caxis([-4, 4]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','UI anomaly (m^{2} s^{-1})','FontSize',18,'FontName','Times New Roman');

%% 越南近岸夏季
[Lon2, Lat2]=meshgrid(Lon,Lat);
figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[106 116],'lat',[5 17]);
m_contourf(Lon,Lat,MHWs_UI_VN_Season{2}',50,'linestyle','none');
shading interp
hold on
skip = 3;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    MHWs_U_Season{2}(1:skip:end,1:skip:end)', ...
    MHWs_V_Season{2}(1:skip:end,1:skip:end)', ...
    'k','linewidth',1.5);
hold on
[i,j] = find(SigMaskUI_VN_Season{2}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.8 .8 .8]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[105:3:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(141,14));
caxis([-4, 4]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','UI anomaly (m^{2} s^{-1})','FontSize',18,'FontName','Times New Roman');
hold on
lon_box = [107.5 113.5 113.5 107.5 107.5];
lat_box = [8.5   8.5   13.5   13.5   8.5];
m_line(lon_box, lat_box, 'color','red','linewidth',1.5);

%% 越南近岸秋季
figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[2 25]);
m_contourf(Lon,Lat,MHWs_UI_VN_Season{3}',50,'linestyle','none');
shading interp
hold on
[i,j] = find(SigMaskUI_VN_Season{3}==1);
m_scatter(Lon(i),Lat(j),2,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.8 .8 .8]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(141,14));
caxis([-4,4]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','UI anomaly (m^{2} s^{-1})','FontSize',18,'FontName','Times New Roman');

%% 越南近岸冬季
figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[2 25]);
m_contourf(Lon,Lat,MHWs_UI_VN_Season{4}',50,'linestyle','none');
shading interp
hold on
[i,j] = find(SigMaskUI_VN_Season{4}==1);
m_scatter(Lon(i),Lat(j),2,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.8 .8 .8]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(141,14));
caxis([-4, 4]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','UI anomaly (m^{2} s^{-1})','FontSize',18,'FontName','Times New Roman');
hold on
lon_box = [117   121    121 117  117];
lat_box = [16.5  16.5   21  21  16.5];
m_line(lon_box, lat_box, 'color','k','linewidth',1.5);

%% 吕宋近岸冬季
[Lon2, Lat2]=meshgrid(Lon,Lat);

figure('Position',[200,200,900,800],'Resize','off','Color','w');
m_proj('equidistant','lon',[113 123],'lat',[13 25]);
m_contourf(Lon,Lat,MHWs_UI_LZ_Season{4}',80,'linestyle','none');
shading interp
hold on
skip = 3;
m_quiver(Lon2(1:skip:end,1:skip:end), Lat2(1:skip:end,1:skip:end), ...
    MHWs_U_Season{4}(1:skip:end,1:skip:end)', ...
    MHWs_V_Season{4}(1:skip:end,1:skip:end)', ...
    'k','linewidth',1.5);

hold on
[i,j] = find(SigMaskUI_LZ_Season{4}==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');
m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[.8 .8 .8]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,...
    'xtick',[105:4:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(141,14));
caxis([-4, 4]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k','fontname','times');
set(get(cb,'ylabel'),'string','UI anomaly (m^{2} s^{-1})','FontSize',18,'FontName','Times New Roman');
hold on
lon_box = [117   121    121 117  117];
lat_box = [16.5  16.5   21  21  16.5];
m_line(lon_box, lat_box, 'color','k','linewidth',1.5);

%% 夏季上升流区
lon1_min = 109; lon1_max = 111;
lat1_min = 10;   lat1_max = 12;
ix1 = find(Lon >= lon1_min & Lon <= lon1_max);
iy1 = find(Lat >= lat1_min & Lat <= lat1_max);

MHW_A_region2 = MHW_ui_VN_Season{2}(ix1, iy1);
MHW_A_region2 = MHW_A_region2(:);
MHW_A_region2 = MHW_A_region2(~isnan(MHW_A_region2));
Clim_A_region2 = Clim_ui_VN_Season{2}(ix1, iy1);
Clim_A_region2 = Clim_A_region2(:);
Clim_A_region2 = Clim_A_region2(~isnan(Clim_A_region2));

%% 冬季上升流区
lon2_min = 118.5;   lon2_max = 121;
lat2_min = 18;  lat2_max = 20;
ix2 = find(Lon >= lon2_min & Lon <= lon2_max);
iy2 = find(Lat >= lat2_min & Lat <= lat2_max);

MHW_B_region4 = MHW_ui_LZ_Season{4}(ix2, iy2);
MHW_B_region4 = MHW_B_region4(:);
MHW_B_region4 = MHW_B_region4(~isnan(MHW_B_region4));
Clim_B_region4 = Clim_ui_LZ_Season{4}(ix2, iy2);
Clim_B_region4 = Clim_B_region4(:);
Clim_B_region4 = Clim_B_region4(~isnan(Clim_B_region4));
