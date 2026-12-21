%% 南海四季热浪天数和平均强度
%% 逐日 SST
clc,clear;close all;

% 按年拼接 NOAA OISST 的备选读取方式
% sst_full=NaN(100,100,datenum(2025,12,31)-datenum(1982,1,1)+1);
% for i=1982:2025;
%     file_here=['sst_' num2str(i)];
%     load(file_here);
%     eval(['data_here=sst_' num2str(i) ';'])
%     sst_full(:,:,(datenum(i,1,1):datenum(i,12,31))-datenum(1982,1,1)+1)=data_here;
% end
% sst_full(sst_full < 0 | sst_full > 45) = NaN;
% 1982 to 2025.

load sst_19822025.mat;
load sst_Lon_Lat.mat;

%% 识别海洋热浪（Hobday et al., 2016）
tic
[MHW,mclim,m90,mhw_ts]=detect(sst_full,datenum(1982,1,1):datenum(2025,12,31),datenum(1995,1,1),datenum(2024,12,31),datenum(1998,1,1),datenum(2024,12,31));
toc
% 气候基期为 1995–2024 年，统计时段为 1998–2024 年。
%% 日期及陆地掩膜
date_used=datevec(datenum(1998,1,1):datenum(2024,12,31));

land_index=isnan(nanmean(mhw_ts,3));

% 按月统计
% mhwday_month=NaN(size(mhw_ts,1),size(mhw_ts,2),12);      % lon-lat-month
% mhwday_month_sum=NaN(size(mhw_ts,1),size(mhw_ts,2),12);  % lon-lat-month
% mhwint_month=NaN(size(mhw_ts,1),size(mhw_ts,2),12);      % lon-lat-month
% for i=1:12
%     index_used=date_used(:,2)==i;
%     mhwday_month(:,:,i)=sum(~isnan(mhw_ts(:,:,index_used)),3,'omitnan')./(2024-1998+1);
%     mhwday_month_sum(:,:,i)=sum(~isnan(mhw_ts(:,:,index_used)),3,'omitnan');
%     mhwint_month(:,:,i)=mean(mhw_ts(:,:,index_used),3,'omitnan');
% end
% mhwday_month(repmat(land_index,1,1,12))=nan;

%% 分季节统计热浪天数和强度
% 春季 3–5 月，夏季 6–8 月，秋季 9–11 月，冬季 12 月至次年 2 月。

seas=[3 4 5;...
    6 7 8;...
    9 10 11;...
    12 1 2];

mhwday_season4=NaN(size(mhw_ts,1),size(mhw_ts,2),4);
mhwint_seas=NaN(size(mhw_ts,1),size(mhw_ts,2),4);
nyear=2024-1998+1;
for i=1:4
    index_used=ismember(date_used(:,2),seas(i,:));

    mhwday_season4(:,:,i)=sum(~isnan(mhw_ts(:,:,index_used)),3,'omitnan')./nyear;

    mhwint_seas(:,:,i)=mean(mhw_ts(:,:,index_used),3,'omitnan');  % 按季节对所有有效热浪日求平均

end

mhwday_season4(repmat(land_index,1,1,4))=nan;

%% 四季分布图
m_proj('miller','lon',[nanmin(Lon(:))  nanmax(Lon(:))],'lat',[nanmin(Lat(:))   nanmax(Lat(:))]);
name_used={'SPR','SUM','AUT','WIN'};

for i=1:4
    subplot(2,4,i);
    m_pcolor(Lon,Lat,(mhwint_seas(:,:,i))');
    shading interp
    m_gshhs_l('patch',[0.7 0.7 0.7]);
    m_grid('linestyle','none','box','on','tickdir','in');
    colormap(m_colmap('diverging',22));
    caxis([0 2.5]);
    s=colorbar('location','southoutside');
    title(['MHW intensity (^{o}C)-' name_used{i}]);
end

for i=1:4
    subplot(2,4,i+4);
    m_pcolor(Lon,Lat,(mhwday_season4(:,:,i))');
    shading interp
    m_gshhs_l('patch',[0.7 0.7 0.7]);
    m_grid('linestyle','none','box','on','tickdir','in');
    colormap(m_colmap('diverging',22));
    caxis([0 12]);
    s=colorbar('location','southoutside');
    title(['MHW days/Season-',name_used{i}]);
end
