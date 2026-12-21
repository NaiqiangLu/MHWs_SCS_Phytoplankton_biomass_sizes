%% CCMP 风场、上升流指数和风应力旋度
clear;clc;close all;

load CCMP_wind1998_2024.mat;
%% 海水密度、空气密度及科氏参数
[lo,la]=meshgrid(Lon,Lat);
rhoa_sea=1.025*10^3;   % 海水密度（kg m^-3）
rhoa_air=1.293;        % 空气密度（kg m^-3）
Ommiga=7.292*10^(-5);   % 地球自转角速度（rad s^-1）
f=2*Ommiga*sind(la');   % 科氏参数（s^-1）
Re = 6371000;    % 地球半径（m）
%% 风应力和上升流指数
U = hypot(u,v);
Cd=(0.8+0.065*U).*10^-3;  % 风阻系数

taou=rhoa_air.*Cd.*U.*u;   % 东向风应力
taov=rhoa_air.*Cd.*U.*v;   % 北向风应力
tao = hypot(taou, taov);

VN_angle=10;  % 越南沿岸夹角（°）
LZ_angle=45;  % 吕宋沿岸夹角（°）
UI_VN = (tao./(f*rhoa_sea)).*cosd(VN_angle);  % 越南上升流指数（m^2 s^-1）
UI_LZ = (tao./(f*rhoa_sea)).*cosd(LZ_angle);  % 吕宋上升流指数（m^2 s^-1）

% 两组上升流指数均为全年逐日值，季节和区域在统计时筛选。
%% 逐日风应力旋度
[dx_deg,~] = gradient(lo);
[~,dy_deg] = gradient(la);
dx_dis = dx_deg.*(cosd(la)*Re)*2*pi/360;  % 东西向网格距离随纬度变化（m）
dy_dis = dy_deg.*Re*2*pi/360;

curl=nan(size(tao,1),size(tao,2),size(tao,3));
for n=1:size(taou,3)
tu=taou(:,:,n);
tv=taov(:,:,n);
[~,dtaux_dy] = gradient(tu');
[dtauy_dx,~] = gradient(tv');
curlz_latlon = dtauy_dx./dx_dis-dtaux_dy./dy_dis;
curl(:,:,n) = curlz_latlon';    % 旋度单位为 N m^-3，存为经度 × 纬度 × 日期
end

save('UI&curl1998-2024.mat','curl',"UI_LZ","UI_VN","Lon","Lat");

%% 越南和吕宋近岸的上升流指数
Ui1=nanmean(UI_VN(:,:,213:243),3); % 1998 年 8 月
figure('Position',[200,200,1000,900],'Color','W','Resize','off');
m_proj('equidistant','lon',[105 123],'lat',[5  25]);
m_contourf(Lon,Lat,Ui1',500,'linestyle','none');
hold on
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.6,0.6,0.6]);
m_grid('linestyle','none','box','on','linewidth',1.1,'fontname','times','fontsize',20,'xticklabel', []);
hold on
title('Aug UI(m^{2}s^{-1})');
colormap(nclCM(382,28));
caxis([0   3]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.2,'fontsize',18,'edgecolor','k');
ylabel(cb,'UI(m^{2} s^{-1})','FontName','times','FontSize',18)

Ui2=nanmean(UI_LZ(:,:,335:365),3); % 1998 年 12 月
figure('Position',[200,200,1000,900],'Color','W','Resize','off');
m_proj('equidistant','lon',[105 123],'lat',[5  25]);
m_contourf(Lon,Lat,Ui2',500,'linestyle','none');
hold on
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.6,0.6,0.6]);
m_grid('linestyle','none','box','on','linewidth',1.1,'fontname','times','fontsize',20,'xticklabel', []);
hold on
title('Dec UI(m^{2}s^{-1})');
colormap(nclCM(382,28));
caxis([1   7]);
cb=colorbar('southoutside');
set(cb,'linewidth',1.2,'fontsize',18,'edgecolor','k');
ylabel(cb,'UI(m^{2}s^{-1})','FontName','times','FontSize',18)

%% 8 月和 12 月风应力旋度
curl1=nanmean(curl(:,:,213:243),3); % 1998 年 8 月

curl_plot1 = curl1 ./ 1e-6;

figure('Position',[200,200,1000,900],'Color','W','Resize','off');
m_proj('equidistant','lon',[105 123],'lat',[5  25]);
m_contourf(Lon,Lat,curl_plot1',500,'linestyle','none');
shading interp
hold on
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.6,0.6,0.6]);
m_grid('linestyle','none','box','on','linewidth',1.1,'fontname','times','fontsize',20,'xticklabel', []);
hold on
colormap(nclCM(382,28));
caxis([-1   1]);
title('Aug wind stress curl (10^{-6} N m^{-3})');
cb = colorbar;
set(cb,'linewidth',1.2,'fontsize',18,'edgecolor','k');
ylabel(cb,'10^{-6} N m^{-3}');

curl2=nanmean(curl(:,:,335:365),3); % 1998 年 12 月
curl_plot2 = curl2 ./ 1e-6;
figure('Position',[200,200,1000,900],'Color','W','Resize','off');
m_proj('equidistant','lon',[105 123],'lat',[5  25]);
m_contourf(Lon,Lat,curl_plot2',500,'linestyle','none');
shading interp
hold on
m_gshhs_i('linewidth',1,'color','k');
m_gshhs_i('patch',[0.6,0.6,0.6]);
m_grid('linestyle','none','box','on','linewidth',1.1,'fontname','times','fontsize',20,'xticklabel', []);
hold on
colormap(nclCM(382,28));
caxis([-2.5   2.5]);
title('Dec wind stress curl (10^{-6} N m^{-3})');
cb = colorbar;
set(cb,'linewidth',1.2,'fontsize',18,'edgecolor','k');
ylabel(cb,'10^{-6} N m^{-3}');
