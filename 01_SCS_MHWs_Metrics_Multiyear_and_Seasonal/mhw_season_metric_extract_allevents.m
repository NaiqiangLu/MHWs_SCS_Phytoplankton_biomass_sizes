%% 南海逐日 SST
clc,clear;close all;

load sst_19822025.mat;
load sst_Lon_Lat.mat;

%% 识别海洋热浪（Hobday et al., 2016）
% 气候基期为 1995–2024 年，统计时段为 1998–2024 年。
tic
[MHW,mclim,m90,mhw_ts]=detect(sst_full,datenum(1982,1,1):datenum(2025,12,31),datenum(1995,1,1),datenum(2024,12,31),datenum(1998,1,1),datenum(2024,12,31));
toc

%% 按热浪日统计各季总天数和平均强度
seas = [3 4 5;
    6 7 8;
    9 10 11;
    12 1 2];
name_used = {'Spring','Summer','Autumn','Winter'};

date_used = datevec(datenum(1998,1,1):datenum(2024,12,31));
nyears = 2024 - 1998 + 1;

land_index = isnan(nanmean(mhw_ts,3));

mhwday_seas = NaN(size(mhw_ts,1),size(mhw_ts,2),4);

for i = 1:4
    index_used = ismember(date_used(:,2), seas(i,:));
    mhwday_seas(:,:,i) = ...
        sum(~isnan(mhw_ts(:,:,index_used)),3,'omitnan')./nyears;
end

mhwday_seas(repmat(land_index,1,1,4)) = NaN;

mhwint_seas = NaN(size(mhw_ts,1),size(mhw_ts,2),4);

for i = 1:4
    index_used = ismember(date_used(:,2), seas(i,:));
    mhwint_seas(:,:,i) = mean(mhw_ts(:,:,index_used),3,'omitnan');
end

mhwint_seas(repmat(land_index,1,1,4)) = NaN;

%% 按事件起始月份统计频次、持续时间、累计强度和最大强度
nx = size(mhw_ts,1);
ny = size(mhw_ts,2);

freq_seas   = NaN(nx,ny,4);
dur_seas    = NaN(nx,ny,4);
cumint_seas = NaN(nx,ny,4);
maxint_seas = NaN(nx,ny,4);

nevents = height(MHW);

freq_tmp   = zeros(nx,ny,4);
dur_tmp    = cell(nx,ny,4);
cumint_tmp = cell(nx,ny,4);
maxint_tmp = cell(nx,ny,4);

for i = 1:nevents

    % 跨季事件按起始月归类。
    t = datenum(num2str(MHW.mhw_onset(i)),'yyyymmdd');
    m = month(datetime(t,'ConvertFrom','datenum'));

    if ismember(m,[3 4 5])
        s = 1;
    elseif ismember(m,[6 7 8])
        s = 2;
    elseif ismember(m,[9 10 11])
        s = 3;
    else
        s = 4;
    end

    ix = MHW.xloc(i);
    iy = MHW.yloc(i);

    freq_tmp(ix,iy,s) = freq_tmp(ix,iy,s) + 1;

    dur_tmp{ix,iy,s}(end+1) = MHW.mhw_dur(i);

    cumint_tmp{ix,iy,s}(end+1) = MHW.int_cum(i);

    maxint_tmp{ix,iy,s}(end+1) = MHW.int_max(i);

end

for i=1:nx
    for j=1:ny
        for s=1:4

            freq_seas(i,j,s) = freq_tmp(i,j,s)./nyears;   % 各季平均每年的热浪次数
            if ~isempty(dur_tmp{i,j,s})
                dur_seas(i,j,s) = mean(dur_tmp{i,j,s});
            end

            if ~isempty(cumint_tmp{i,j,s})
                cumint_seas(i,j,s) = mean(cumint_tmp{i,j,s});
            end

            if ~isempty(maxint_tmp{i,j,s})
                maxint_seas(i,j,s) = mean(maxint_tmp{i,j,s});
            end

        end
    end
end

freq_seas(repmat(land_index,1,1,4))   = NaN;
dur_seas(repmat(land_index,1,1,4))    = NaN;
cumint_seas(repmat(land_index,1,1,4)) = NaN;
maxint_seas(repmat(land_index,1,1,4)) = NaN;

%% 提取两个上升流区的热浪事件
mhw = MHW{:,:};

%% 区域范围
x1 = find(Lon>=109 & Lon<=111);
y1 = find(Lat>=10  & Lat<=12);

x2 = find(Lon>=118.5 & Lon<=121);
y2 = find(Lat>=18    & Lat<=20);

nx1 = length(x1);
ny1 = length(y1);

nx2 = length(x2);
ny2 = length(y2);

season = [3 4 5;
          6 7 8;
          9 10 11;
          12 1 2];

%% 越南近岸夏季
loc_plot = MHWs_Season_judge(mhw,season(2,:));

summer_event = [];

for i = 1:length(loc_plot)

    k = loc_plot(i);

    if ismember(MHW.xloc(k),x1) && ismember(MHW.yloc(k),y1)

        summer_event(end+1)=k;

    end

end

Ns = length(summer_event);

Region1_Frequency = NaN(nx1,ny1,Ns);
Region1_Duration  = NaN(nx1,ny1,Ns);
Region1_CumInt    = NaN(nx1,ny1,Ns);
Region1_MaxInt    = NaN(nx1,ny1,Ns);
Region1_MeanInt   = NaN(nx1,ny1,Ns);
Region1_TotalDays = NaN(nx1,ny1,Ns);

for n=1:Ns

    k=summer_event(n);

    ix=find(x1==MHW.xloc(k));
    iy=find(y1==MHW.yloc(k));

    Region1_Frequency(ix,iy,n)=1;

    Region1_Duration(ix,iy,n)=MHW.mhw_dur(k);

    Region1_CumInt(ix,iy,n)=MHW.int_cum(k);

    Region1_MaxInt(ix,iy,n)=MHW.int_max(k);

    Region1_MeanInt(ix,iy,n)=MHW.int_mean(k);

    Region1_TotalDays(ix,iy,n)=MHW.mhw_dur(k);

end

%% 汇总夏季事件
Region1_Frequency_col = Region1_Frequency(:);
Region1_Frequency_col(isnan(Region1_Frequency_col))=[];

Region1_TotalDays_col = Region1_TotalDays(:);
Region1_TotalDays_col(isnan(Region1_TotalDays_col))=[];

Region1_MeanInt_col = Region1_MeanInt(:);
Region1_MeanInt_col(isnan(Region1_MeanInt_col))=[];

Region1_Duration_col = Region1_Duration(:);
Region1_Duration_col(isnan(Region1_Duration_col))=[];

Region1_CumInt_col = Region1_CumInt(:);
Region1_CumInt_col(isnan(Region1_CumInt_col))=[];

Region1_MaxInt_col = Region1_MaxInt(:);
Region1_MaxInt_col(isnan(Region1_MaxInt_col))=[];

%% 吕宋近岸冬季
loc_plot = MHWs_Season_judge(mhw,season(4,:));

winter_event = [];

for i=1:length(loc_plot)

    k = loc_plot(i);

    if ismember(MHW.xloc(k),x2) && ismember(MHW.yloc(k),y2)

        winter_event(end+1)=k;

    end

end

Nw = length(winter_event);

Region2_Frequency = NaN(nx2,ny2,Nw);
Region2_Duration  = NaN(nx2,ny2,Nw);
Region2_CumInt    = NaN(nx2,ny2,Nw);
Region2_MaxInt    = NaN(nx2,ny2,Nw);
Region2_MeanInt   = NaN(nx2,ny2,Nw);
Region2_TotalDays = NaN(nx2,ny2,Nw);

for n=1:Nw

    k=winter_event(n);

    ix=find(x2==MHW.xloc(k));
    iy=find(y2==MHW.yloc(k));

    Region2_Frequency(ix,iy,n)=1;

    Region2_Duration(ix,iy,n)=MHW.mhw_dur(k);

    Region2_CumInt(ix,iy,n)=MHW.int_cum(k);

    Region2_MaxInt(ix,iy,n)=MHW.int_max(k);

    Region2_MeanInt(ix,iy,n)=MHW.int_mean(k);

    Region2_TotalDays(ix,iy,n)=MHW.mhw_dur(k);

end

%% 汇总冬季事件
Region2_Frequency_col = Region2_Frequency(:);
Region2_Frequency_col(isnan(Region2_Frequency_col))=[];

Region2_TotalDays_col = Region2_TotalDays(:);
Region2_TotalDays_col(isnan(Region2_TotalDays_col))=[];

Region2_MeanInt_col = Region2_MeanInt(:);
Region2_MeanInt_col(isnan(Region2_MeanInt_col))=[];

Region2_Duration_col = Region2_Duration(:);
Region2_Duration_col(isnan(Region2_Duration_col))=[];

Region2_CumInt_col = Region2_CumInt(:);
Region2_CumInt_col(isnan(Region2_CumInt_col))=[];

Region2_MaxInt_col = Region2_MaxInt(:);
Region2_MaxInt_col(isnan(Region2_MaxInt_col))=[];
