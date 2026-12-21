%% CCMP 风速及东、北向风分量的逐日气候态（1998–2024）
clc; clear; close all;
tic

data_path = 'E:\第二篇\wind1998-2024';
load(fullfile(data_path,'CCMP_wind1998_2024.mat'));

[ni,nj,ndays] = size(u);
fprintf('Wind data size: %d x %d x %d\n',ni,nj,ndays);

u(abs(u)>100)   = NaN;
v(abs(v)>100)   = NaN;
ws(ws<0)        = NaN;

dates_all = datetime(1998,1,1):datetime(2024,12,31);

if length(dates_all) ~= ndays
    error('时间长度与数据天数不一致');
end

u_sum   = zeros(ni,nj,366);
v_sum   = zeros(ni,nj,366);
ws_sum  = zeros(ni,nj,366);

u_count  = zeros(ni,nj,366);
v_count  = zeros(ni,nj,366);
ws_count = zeros(ni,nj,366);

fprintf('Start accumulating climatology...\n');

for d = 1:ndays

    date_now = dates_all(d);

    y = year(date_now);
    m = month(date_now);

    leap = (mod(y,4)==0 & mod(y,100)~=0) | mod(y,400)==0;

    doy = day(date_now,'dayofyear');

    if ~leap && m>=3  % 平年从 3 月 1 日起，日序后移一天
        doy = doy + 1;
    end

    u_data  = u(:,:,d);
    v_data  = v(:,:,d);
    ws_data = ws(:,:,d);

    valid_u  = ~isnan(u_data);
    valid_v  = ~isnan(v_data);
    valid_ws = ~isnan(ws_data);

    u_tmp = u_data;   u_tmp(~valid_u) = 0;
    v_tmp = v_data;   v_tmp(~valid_v) = 0;
    ws_tmp = ws_data; ws_tmp(~valid_ws) = 0;

    u_sum(:,:,doy)  = u_sum(:,:,doy)  + u_tmp;
    v_sum(:,:,doy)  = v_sum(:,:,doy)  + v_tmp;
    ws_sum(:,:,doy) = ws_sum(:,:,doy) + ws_tmp;

    u_count(:,:,doy)  = u_count(:,:,doy)  + valid_u;
    v_count(:,:,doy)  = v_count(:,:,doy)  + valid_v;
    ws_count(:,:,doy) = ws_count(:,:,doy) + valid_ws;

    if mod(d,365)==0
        fprintf('Processed %d / %d\n',d,ndays);
    end
end

u_clim  = u_sum ./ u_count;
v_clim  = v_sum ./ v_count;
ws_clim = ws_sum ./ ws_count;

u_clim(u_count==0)   = NaN;
v_clim(v_count==0)   = NaN;
ws_clim(ws_count==0) = NaN;

save(fullfile(data_path,'climWind_1998_2024.mat'), ...
    'u_clim','v_clim','ws_clim','Lon','Lat','-v7.3');

fprintf('Wind climatology saved successfully!\n');

toc
