% 用 mclim 计算 1998–2024 年风速气候态
clc,clear;close all;
load CCMP_wind1998_2024.mat;

Clim_ws=mclim(ws,datenum(1998,1,1):datenum(2024,12,31),...
    datenum(1998,1,1),datenum(2024,12,31),31);

save('mhw_climway_WS.mat',"Clim_ws","Lon","Lat");
