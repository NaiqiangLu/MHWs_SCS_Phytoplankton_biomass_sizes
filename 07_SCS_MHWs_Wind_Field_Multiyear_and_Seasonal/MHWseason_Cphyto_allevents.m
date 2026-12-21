%% 越南近岸夏季和吕宋近岸冬季的逐事件 Cphyto 异常
clear;clc;

%% Cphyto 及其逐日气候态
load Cphyto_025.mat

Cphyto(Cphyto< 0)=NaN;

Cphyto = permute(Cphyto,[2 1 3]);

load climCphyto.mat

Cphyto_clim = permute(Cphyto_clim,[2 1 3]);

studytime = datenum(1998,1,1):datenum(2024,12,31);

period_plot_v = datevec(studytime);

period_unique = datevec(datenum(2016,1,1):datenum(2016,12,31));

% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot] = ismember(period_plot_v(:,2:3),...
                        period_unique(:,2:3),'rows');

mCphyto = squeeze(Cphyto_clim(:,:,loc_plot));

%% 识别热浪
load sst_19822025.mat

[MHW,~,~,~] = detect(...
    sst_full,...
    datenum(1982,1,1):datenum(2025,12,31),...
    datenum(1995,1,1),...
    datenum(2024,12,31),...
    datenum(1998,1,1),...
    datenum(2024,12,31),...
    'Threshold',0.9);

mhw = MHW{:,:};

%% 区域范围
load sst_Lon_Lat.mat

x1 = find(Lon>=109 & Lon<=111);
y1 = find(Lat>=10  & Lat<=12);

x2 = find(Lon>=118.5 & Lon<=121);
y2 = find(Lat>=18    & Lat<=20);

%% 越南近岸夏季
loc_summer = MHWs_Season_judge(mhw,[6 7 8]);

mhw_summer = mhw(loc_summer,:);

Region1_CphytoEvent = [];

for k = 1:size(mhw_summer,1)

    ix = mhw_summer(k,8);
    iy = mhw_summer(k,9);

    if ~ismember(ix,x1) || ~ismember(iy,y1)
        continue
    end

    t1 = datenum(num2str(mhw_summer(k,1)),'yyyymmdd');
    t2 = datenum(num2str(mhw_summer(k,2)),'yyyymmdd');

    mhw_time = t1:t2;

    mhw_cphyto = squeeze(...
        Cphyto(ix,iy,mhw_time-datenum(1998,1,1)+1));

    clim_cphyto = squeeze(...
        mCphyto(ix,iy,mhw_time-datenum(1998,1,1)+1));

    mhw_cphyto(mhw_cphyto< 0)=NaN;
    clim_cphyto(clim_cphyto< 0)=NaN;

    % 先算逐日相对异常（%），再取事件期间的平均值。
    rcphyto = nanmean(...
        ((mhw_cphyto-clim_cphyto)./clim_cphyto).*100);

    Region1_CphytoEvent(end+1,1)=rcphyto;

end

%% 吕宋近岸冬季
loc_winter = MHWs_Season_judge(mhw,[12 1 2]);

mhw_winter = mhw(loc_winter,:);

Region2_CphytoEvent = [];

for k = 1:size(mhw_winter,1)

    ix = mhw_winter(k,8);
    iy = mhw_winter(k,9);

    if ~ismember(ix,x2) || ~ismember(iy,y2)
        continue
    end

    t1 = datenum(num2str(mhw_winter(k,1)),'yyyymmdd');
    t2 = datenum(num2str(mhw_winter(k,2)),'yyyymmdd');

    mhw_time = t1:t2;

    mhw_cphyto = squeeze(...
        Cphyto(ix,iy,mhw_time-datenum(1998,1,1)+1));

    clim_cphyto = squeeze(...
        mCphyto(ix,iy,mhw_time-datenum(1998,1,1)+1));

    mhw_cphyto(mhw_cphyto< 0)=NaN;
    clim_cphyto(clim_cphyto< 0)=NaN;

    rcphyto = nanmean(...
        ((mhw_cphyto-clim_cphyto)./clim_cphyto).*100);

    Region2_CphytoEvent(end+1,1)=rcphyto;

end

%% 有效事件数
disp(['Region1 Summer Events = ',num2str(length(Region1_CphytoEvent))])
disp(['Region2 Winter Events = ',num2str(length(Region2_CphytoEvent))])
