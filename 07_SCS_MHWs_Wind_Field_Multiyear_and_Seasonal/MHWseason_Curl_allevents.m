%% 越南近岸夏季和吕宋近岸冬季的逐事件风应力旋度异常
clear;clc;close all;

%% 逐日数据
load UI&curl1998-2024.mat
load UI_Curl_clim1998_2024.mat

load sst_19822025.mat
load sst_Lon_Lat.mat

%% 匹配逐日气候态
studytime = datenum(1998,1,1):datenum(2024,12,31);

period_plot_v = datevec(studytime);

period_unique = datevec(datenum(2016,1,1):datenum(2016,12,31));

% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot] = ismember(period_plot_v(:,2:3),...
                        period_unique(:,2:3),'rows');

mCurl = Curl_clim(:,:,loc_plot);

%% 识别热浪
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
x1 = find(Lon>=109 & Lon<=111);
y1 = find(Lat>=10  & Lat<=12);

x2 = find(Lon>=118.5 & Lon<=121);
y2 = find(Lat>=18    & Lat<=20);

%% 事件序列
Region1_CurlEvent = [];

Region2_CurlEvent = [];

%% 季节划分
season = [3 4 5;
          6 7 8;
          9 10 11;
          12 1 2];

%% 逐格提取事件
for seasonal = 1:4

    loc_plot = MHWs_Season_judge(mhw,season(seasonal,:));

    mhw_season = mhw(loc_plot,:);

    % 事件表第 8、9 列为格点索引。
    loc_full = unique(mhw_season(:,8:9),'rows');

    for m = 1:size(loc_full,1)

        loc_here = loc_full(m,:);

        mhw_here = mhw_season(...
            mhw_season(:,8)==loc_here(1) & ...
            mhw_season(:,9)==loc_here(2),:);

        period_mhw = [...
            datenum(num2str(mhw_here(:,1)),'yyyymmdd'),...
            datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

        % 越南近岸夏季
        if seasonal==2 && ...
                ismember(loc_here(1),x1) && ...
                ismember(loc_here(2),y1)

            vcurl = nan(size(period_mhw,1),1);

            for loc = 1:size(period_mhw,1)

                mhw_time = period_mhw(loc,1):period_mhw(loc,2);

                mhw_curl = squeeze(...
                    curl(loc_here(1),loc_here(2),...
                    mhw_time-datenum(1998,1,1)+1));

                clim_curl = squeeze(...
                    mCurl(loc_here(1),loc_here(2),...
                    mhw_time-datenum(1998,1,1)+1));

                % 每场热浪只对事件内有观测的日期求平均。
                vcurl(loc) = nanmean(mhw_curl-clim_curl);

            end

            Region1_CurlEvent = [Region1_CurlEvent; vcurl];

        end

        % 吕宋近岸冬季
        if seasonal==4 && ...
                ismember(loc_here(1),x2) && ...
                ismember(loc_here(2),y2)

            vcurl = nan(size(period_mhw,1),1);

            for loc = 1:size(period_mhw,1)

                mhw_time = period_mhw(loc,1):period_mhw(loc,2);

                mhw_curl = squeeze(...
                    curl(loc_here(1),loc_here(2),...
                    mhw_time-datenum(1998,1,1)+1));

                clim_curl = squeeze(...
                    mCurl(loc_here(1),loc_here(2),...
                    mhw_time-datenum(1998,1,1)+1));

                vcurl(loc) = nanmean(mhw_curl-clim_curl);

            end

            Region2_CurlEvent = [Region2_CurlEvent; vcurl];

        end

    end

end

%% 剔除缺测值
Region1_CurlEvent(isnan(Region1_CurlEvent)) = [];

Region2_CurlEvent(isnan(Region2_CurlEvent)) = [];

%% 旋度单位换算
Region1_CurlEvent = Region1_CurlEvent ./ 1e-6;

Region2_CurlEvent = Region2_CurlEvent ./ 1e-6;
