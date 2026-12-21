% 1998–2024 年 Chl-a 气候态，按年内日序统计
clc; clear;close all;

path_chla = 'E:\第二篇\chl-a_1998_2024\';

years = 1998:2024;

nx = 601;
ny = 601;

sumchl  = zeros(nx,ny,366);
countchl = zeros(nx,ny,366);

for y = 1:length(years)

    year = years(y);

    file = [path_chla,'chla_',num2str(year),'.mat'];

    load(file,'Chla');

    ndays = size(Chla,3);

    dates = datenum(year,1,1):datenum(year,12,31);

    for d = 1:ndays

        date_current = dates(d);

        doy = date_current - datenum(year,1,0);  % 当年的日序，1 月 1 日为第 1 天

        data = Chla(:,:,d);

        valid = ~isnan(data);

        data(~valid) = 0;

        sumchl(:,:,doy) = sumchl(:,:,doy) + data;  % 累计有效值，缺测日不计入样本数

        countchl(:,:,doy) = countchl(:,:,doy) + valid;

    end

    disp(['Finished year ',num2str(year)])

end

climchl = sumchl ./ countchl;

climchl(countchl == 0) = NaN;

save('climchl_1998_2024.mat','climchl','-v7.3')

disp('Daily climatology calculation finished!')

%% Chl-a 气候态分布
clc,clear;
load climchl_1998_2024.mat
load chla_lat_lon.mat
climchl60=climchl(:,:,60);

figure('pos',[100 100 1000 1000]);
m_proj('equidistant','lon',[100 125],'lat',[0 25]);
m_contourf(lon,lat,climchl60',500,'linestyle','none');
shading interp;
hold on;
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.7,0.7,0.7]);
m_grid('linestyle','none','box','on','linewidth',1,'fontsize',26);

hold on
colormap(m_colmap('jet'));
cb=colorbar;
caxis([0  0.8]);
set(cb,'tickdir','in');
set(cb,'linewidth',1,'fontsize',28,'edgecolor','k','FontName','Times New Roman');
set(cb,'YTick',0:0.2:0.8);
set(get(cb,'ylabel'),'string','Chla(​mg/m^{3})','FontSize',30,'FontName','Times New Roman','FontWeight','bold');
