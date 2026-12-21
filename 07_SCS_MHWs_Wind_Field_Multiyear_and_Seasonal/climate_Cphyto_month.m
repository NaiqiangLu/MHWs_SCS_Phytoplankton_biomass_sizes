%% 夏、冬季 Cphyto 气候态
clear;clc;close all

load('climCphyto.mat');

%% 按闰年日历计算各月平均
month_days=[31 29 31 30 31 30 31 31 30 31 30 31];

clim_month=nan(size(Cphyto_clim,1),...
    size(Cphyto_clim,2),12);

st=1;

for m=1:12

    ed=st+month_days(m)-1;

    clim_month(:,:,m)=mean(...
        Cphyto_clim(:,:,st:ed),...
        3,'omitnan');

    st=ed+1;

end

%% 夏季和冬季的三个月等权平均
summer=mean(clim_month(:,:,[6 7 8]),...
    3,'omitnan');

winter=mean(clim_month(:,:,[12 1 2]),...
    3,'omitnan');

%% 季节平均值取常用对数
summer(summer<=0)=nan;
winter(winter<=0)=nan;

summer_log=log10(summer);
winter_log=log10(winter);

plot_data={summer_log,winter_log};

titles={'Summer (JJA)','Winter (DJF)'};

%% 夏、冬季分布图
figure('Position',[100 200 900 800],...
    'Color','w');

tl=tiledlayout(1,2,...
    'TileSpacing','loose',...
    'Padding','loose');

for k=1:2

    nexttile

    m_proj('equidistant',...
        'lon',[105 123],...
        'lat',[0 25]);

    m_contourf(Lon,Lat,...
        plot_data{k},...
        80,...
        'linestyle','none');

    shading interp
    hold on

    m_gshhs_i('patch',[0.8 0.8 0.8]);
    m_gshhs_i('linewidth',1.2,...
        'color','k');

    m_grid('linestyle','none',...
        'box','on',...
        'linewidth',1.5,...
        'fontsize',16,...
        'fontname','times');

    %% colormap
    colormap(nclCM(172,14))

    caxis([0.4   1.2])

    if k==1

        lon_box=[107.5 113.5 113.5 107.5 107.5];
        lat_box=[8.5 8.5 13.5 13.5 8.5];

        m_line(lon_box,lat_box,...
            'color','red',...
            'linewidth',2);

    elseif k==2

        lon_box=[117 121 121 117 117];
        lat_box=[16.5 16.5 21 21 16.5];

        m_line(lon_box,lat_box,...
            'color','k',...
            'linewidth',2);
    end

end

%% 共用色标
cb=colorbar('southoutside');

set(cb,...
    'Position',[0.25 0.10 0.50 0.03],...
    'tickdir','in',...
    'linewidth',1.2,...
    'fontsize',16,...
    'edgecolor','k',...
    'FontName','Times New Roman');

xlabel(cb,...
    'Cphyto (log_{10}(mg m^{-3}))',...
    'fontsize',18,'FontName','Times New Roman');

%% 保存图件
print('-dtiff','-r300',...
    'Seasonal_log10_Cphyto')

disp('Seasonal Cphyto figure saved.')
