% 混合层平均辐照度逐日气候态（1998–2024）
clc; clear; close all;

data_path = 'E:\第二篇\ML_irradiance';
load(fullfile(data_path,'Ibar1998_2024_corrected.mat'));

Ibarclim = daily_climatology(Ibar,datetime(1998,1,1),datetime(2024,12,31));
save(fullfile(data_path,'Ibarclim_corrected_1998_2024.mat'),'Ibarclim','Lon','Lat','-v7.3');
