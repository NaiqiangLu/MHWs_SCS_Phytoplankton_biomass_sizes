%% 南海 MHW 多年平均、空间趋势和区域年际变化 
% 注意：
% MATLAB R2024a/R2024b。使用 detect.m、mk_test.m、m_map、统计和机器学习工具箱、图像处理工具箱。
% 统计函数放在脚本末尾，不调用或覆盖原有的 mean_and_trend.m 函数。
% 数据为 lon × lat × day。图 1、图 2 使用 1998–2024 年，图 3 使用 1982–2024 年。
clc; clear; close all;

%% 0. 时间、区域和绘图参数
dataDir = pwd;                         % sst_Lon_Lat.mat 和各年 sst_YYYY.mat 所在文件夹
sstYears = 1982:2025;                  % 原始 SST 共 44 年，保留 2025 年供气候态年末窗口使用
climYears = [1995 2024];               % 日气候态和第 90 百分位阈值的基期
years = (1982:2024)';                  % 只检测一次，也是图 3 的年份
mapYears = (1998:2024)';               % 图 1 的多年统计和图 2 的线性回归均限定在这 27 年
minDuration = 5;                       % 至少连续 5 天达到阈值，和原 detect 的默认值一致
scsLon = [105 122]; scsLat = [1 23];   % 图 3 的南海区域平均范围
nboot = 1000;                          % 图 3 的 Bootstrap 重采样次数
metric_used = {'Frequency','MeanInt','MaxInt','CumInt','Duration','Days'};

% 图 1 和图 2 的每一行对应一个子图。保留原色标，后续调整 MaxInt 时只改两个矩阵的第 3 行。
clim_mean = [
     1    3.3       % a  Frequency
     0.5  2.1       % b  MeanInt
     0.5  2.7         % c  MaxInt，所有事件峰值的平均
     7   26         % d  CumInt
     7   15         % e  Duration
    10   35];       % f  Total Days
clim_trend = [
    -0.12   0.23    % a  Frequency
    -0.03   0.025   % b  MeanInt
    -0.04   0.04    % c  MaxInt，年度事件峰值均值的趋势
    -0.81   1.22    % d  CumInt
    -0.45   1.07    % e  Duration
    -0.91   3.42];  % f  Total Days
title_mean = {'Frequency (Count)','MeanInt (°C)','MaxInt (°C)','CumInt (°C days)','Duration (Days)','Total Days (Days)'};
title_trend = {'Frequency (Count/year)','MeanInt (°C/year)','MaxInt (°C/year)', ...
               'CumInt (°C days/year)','Duration (Days/year)','Total days (Days/year)'};
style.font = 'Times New Roman';
style.tickSize = 14; style.titleSize = 18; style.noteSize = 16;
style.frameWidth = 2; style.curveWidth = 2.5; style.fitWidth = 3;
style.boxWidth = 1.5; style.barWidth = 1.5; style.dotSize = 1.5;
style.mapLon = [105 123]; style.mapLat = [0 25]; style.xtick = 106:5:123;
style.mapPosition = [50 50 1100 900]; style.tsPosition = [100 100 1600 900];
style.wscs = [107.5 113.5 8.5 13.5];   % 南海西部上升流系统，红框
style.luzon = [117 121 16.5 21];       % 吕宋上升流系统，黑框

%% 1. Loading data，逐年加载 NOAA OI SST V2 数据
S = load(fullfile(dataDir,'sst_Lon_Lat.mat'),'Lon','Lat');
Lon = double(S.Lon(:)); Lat = double(S.Lat(:));
nx = numel(Lon); ny = numel(Lat);
if any(diff(Lon) <= 0) || any(diff(Lat) <= 0)
    error('Lon 和 Lat 应为升序坐标，请检查 sst_Lon_Lat.mat。');
end
sstTime = datenum(sstYears(1),1,1):datenum(sstYears(end),12,31);
sst_full = nan(nx,ny,numel(sstTime));   % 沿用原脚本的双精度，避免改变检测阈值附近的判定
for yr = sstYears
    file_here = sprintf('sst_%d',yr);
    S = load(fullfile(dataDir,[file_here '.mat']),file_here);
    data_here = S.(file_here);         % 逐年读取同名变量，例如 sst_1982
    idx = (datenum(yr,1,1):datenum(yr,12,31)) - sstTime(1) + 1;
    if ~isequal(size(data_here),[nx ny numel(idx)])
        error('%s 应为 %d × %d × %d，请检查经纬度顺序和闰年天数。',file_here,nx,ny,numel(idx));
    end
    sst_full(:,:,idx) = data_here;     % 将 1982–2025 年的 16071 天依次拼接到第三维
end
clear S data_here
sst_full(sst_full < 0 | sst_full > 45) = NaN;   % 剔除温度填充值 FillValue
% save('sst_19822025.mat','sst_full','-v7.3');

%% 2. Detecting MHWs，采用 Hobday et al. (2016) 的事件定义
% detect 的三组时间依次为原始 SST 时间、气候态基期、热浪检测时段。
% 保留 1982–2024 年完整的事件表和每日强度，绘制三张图时无需重新运行 detect。
day0 = datenum(years(1),1,1); day1 = datenum(years(end),12,31);
mapDay0 = datenum(mapYears(1),1,1); mapDay1 = datenum(mapYears(end),12,31);
if mapDay0 < day0 || mapDay1 > day1 || day0 < sstTime(1) || day1 > sstTime(end)
    error('请核对时间范围，空间图时段应位于检测时段内，检测时段应位于 SST 时间范围内。');
end
tic
[MHW,mclim,m90,mhw_ts] = detect(sst_full,sstTime,datenum(climYears(1),1,1),datenum(climYears(2),12,31), ...
                               day0,day1,'minDuration',minDuration);
toc
assert(size(mhw_ts,3) == day1-day0+1,'mhw_ts 的时间长度与检测时段不一致。');
% 如需另行检测冷浪，调用方式如下，本脚本绘制的三张图只使用 MHW。
% [MCS,~,m10,mcs_ts] = detect(sst_full,sstTime,datenum(1995,1,1),datenum(2024,12,31),day0,day1,'Event','MCS','Threshold',0.1);

%% 3. 查看前 5 场事件和单格点时间序列（按需取消注释）
% mhw_onset 和 mhw_end 是数值型 YYYYMMDD，只转换日期列，方便查看。
% first = MHW(1:min(5,height(MHW)),:);
% first.mhw_onset = datetime(string(first.mhw_onset),'InputFormat','yyyyMMdd');
% first.mhw_end = datetime(string(first.mhw_end),'InputFormat','yyyyMMdd');
% disp(first)
% 输入依次为 SST、事件表、日气候态、90% 阈值、格点位置、SST 起始年和绘图起止日期。
% figure('Position',[10 10 1000 1000]);
% event_line(sst_full,MHW,mclim,m90,[1 14],sstYears(1),[2023 1 1],[2024 12 31]);
% event_line(sst_full,MCS,mclim,m10,[1 2],sstYears(1),[1994 1 1],[1994 12 31],'Event','MCS','Color',[0.5 0.5 1]);

%% 4. Mean states and trends，计算六项指标的多年平均、逐年场和空间趋势
% annual_data 是 43 年的逐年场。mean_data、annual_map 和 trend_data 只对应 1998–2024 年。
% 原 mean_and_trend 的 data_start 指输入的 mhw_ts 第一天所在年份，这里分别传入对应年份。
annual_data = other_metrics(mhw_ts,years);
mapDays = (mapDay0:mapDay1) - day0 + 1;
mhw_map = mhw_ts(:,:,mapDays);
% 仅处理原五项指标在 1998 年 1 月 1 日的截断问题，避免把不足 5 天的尾段认作新事件。
mhw_map = trim_first_event(mhw_map,MHW,sst_full,sstTime(1),m90,mapDay0,minDuration);
[annual_map,mean_data] = other_metrics(mhw_map,mapYears);
clear mhw_map

% MaxInt 直接读取每场事件的 int_max。图 1 对全部事件等权，图 2、图 3 在每个格点每年内对事件等权。
% count_MaxInt 保存每个格点每年的有效事件数，可用于核查各年样本数。
isMapYear = ismember(years,mapYears);
[mean_data{3},annual_data{3},count_MaxInt] = event_peak_means(MHW,nx,ny,years,isMapYear);
annual_map{3} = annual_data{3}(:,:,isMapYear);
trend_data = cell(1,6); p_data = cell(1,6);
for k = 1:numel(metric_used)
    % 每个格点只用 1998–2024 年的逐年指标回归。p_data 为原图使用的显著性标记，1 表示显著。
    [trend_data{k},p_data{k}] = grid_trend(annual_map{k},mapYears,isfinite(mean_data{1}),strcmp(metric_used{k},'MaxInt'));
end
% 保留原有变量名。annual_MaxInt 等逐年变量为 43 年，annual_map{3} 则是供图 2c 回归的 27 年。
[mean_Frequency,mean_MeanInt,mean_MaxInt,mean_CumInt,mean_Duration,mean_Days] = mean_data{:};
[annual_Frequency,annual_MeanInt,annual_MaxInt,annual_CumInt,annual_Duration,annual_Days] = annual_data{:};
[trend_Frequency,trend_MeanInt,trend_MaxInt,trend_CumInt,trend_Duration,trend_Days] = trend_data{:};
[p_Frequency,p_MeanInt,p_MaxInt,p_CumInt,p_Duration,p_Days] = p_data{:};

%% 5. Figure 1 和 Figure 2，多年平均及线性趋势空间分布
% 调整色标后只需依次运行第 0 节和本节，无需重新检测。两图均为 2 × 3 布局，趋势图叠加显著性黑点。
fig1 = plot_maps(Lon,Lat,mean_data,clim_mean,title_mean,{},style);
fig2 = plot_maps(Lon,Lat,trend_data,clim_trend,title_trend,p_data,style);

%% 6. Figure 3，南海区域年际变化及趋势分析
% 每年先得到格点指标，再对 105°–122°E、1°–23°N 内的有效格点等权平均。
% MaxInt 每个格点每年只贡献一个平均峰值。无事件的格点年为 NaN，不将其补为 0。
x = find(Lon >= scsLon(1) & Lon <= scsLon(2));
y = find(Lat >= scsLat(1) & Lat <= scsLat(2));
if isempty(x) || isempty(y)
    error('南海区域与输入经纬度没有交集。');
end
plotOrder = [1 6 5 4 3 2];             % 图 3 的 e 为 MaxInt，f 为 MeanInt
regional = nan(numel(years),6);
for k = 1:6
    tmp = annual_data{plotOrder(k)}(x,y,:);
    regional(:,k) = reshape(mean(tmp,[1 2],'omitnan'),[],1);
end
% 提取南海年际平均指标。下列六列与图 3 的黑色折线逐年对应，方便直接复制。
frequency = regional(:,1); days = regional(:,2); duration = regional(:,3);
cumint = regional(:,4); maxint = regional(:,5); meanint = regional(:,6);
SCS_annual = table(years,frequency,days,duration,cumint,maxint,meanint, ...
    'VariableNames',{'Year','Frequency','Days','Duration','CumInt','MaxInt','MeanInt'});
fig3 = plot_series(years,regional,title_mean(plotOrder),nboot,style);

%% 局部函数
function [meanMap,annualMap,countMap] = event_peak_means(MHW,nx,ny,years,isMapYear)
% detect 事件表每行是一场已合并的热浪。int_max 是这场热浪相对日气候态的最大 SST 异常。
% 跨年事件只按起始年统计一次。例如 1997 年末开始的热浪不计入 1998 年的 MaxInt。
    onsetYear = floor(double(MHW.mhw_onset)/10000);
    peak = double(MHW.int_max);
    [inPeriod,yearIndex] = ismember(onsetYear,years);
    valid = inPeriod & isfinite(peak);
    group = [double(MHW.xloc(valid)),double(MHW.yloc(valid)),yearIndex(valid)];
    gridSize = [nx ny numel(years)];
    peakSum = accumarray(group,peak(valid),gridSize,@sum,0);
    countMap = accumarray(group,ones(nnz(valid),1),gridSize,@sum,0);

    % 图 2、图 3，每格每年用当年所有有效事件的峰值和除以事件数。无事件时 0/0 得到 NaN。
    annualMap = peakSum ./ countMap;
    % 图 1，27 年所有峰值的总和除以总事件数。不能对各年的均值直接求平均。
    meanMap = sum(peakSum(:,:,isMapYear),3) ./ sum(countMap(:,:,isMapYear),3);
end

function tsMap = trim_first_event(tsMap,MHW,sst,sstStart,m90,mapStart,minDuration)
% 仅用于其余五项指标。原图从 1998 年 1 月 1 日开始独立检测，不能把上一年留下的短尾段算成一场。
% 只检查跨过空间图起点的事件。若事件由多段合并，保留从首个满足持续天数要求的片段开始的部分。
    cutDate = datevec(mapStart);
    cutCode = cutDate(1)*10000 + cutDate(2)*100 + cutDate(3);
    crossing = find(MHW.mhw_onset < cutCode & MHW.mhw_end >= cutCode);
    for r = crossing(:).'
        ix = MHW.xloc(r); iy = MHW.yloc(r);
        last = MHW.mhw_end(r);
        endDay = datenum(floor(last/10000),mod(floor(last/100),100),mod(last,100));
        dates = mapStart:min(endDay,mapStart+size(tsMap,3)-1);
        v = datevec(dates);
        doy = datenum(2000*ones(size(v,1),1),v(:,2),v(:,3)) - datenum(1999,12,31);
        temp = reshape(sst(ix,iy,dates-sstStart+1),[],1);
        threshold = reshape(m90(ix,iy,doy),[],1);
        above = double(temp >= threshold);
        first = find(conv(above,ones(minDuration,1),'valid') >= minDuration,1);
        if isempty(first)
            first = numel(dates) + 1;
        end
        tsMap(ix,iy,1:first-1) = NaN;
    end
end

function [annual,avg] = other_metrics(ts,years)
% 沿用原 mean_and_trend 的五项统计定义，合并原来重复的遍历。第 3 个位置留给 MaxInt。
% 频率为事件次数，平均强度按热浪日平均，累计强度和持续时间按事件平均，总天数按实际日历日计算。
    [nx,ny,nd] = size(ts);
    nt = numel(years);
    dt = datevec(datenum(years(1),1,1) + (0:nd-1));
    yr = dt(:,1);
    annual = cell(1,6); avg = cell(1,6);
    for k = [1 2 4 5 6]
        annual{k} = nan(nx,ny,nt);
        avg{k} = nan(nx,ny);
    end
    % MeanInt 和 Days 沿时间维统计，每个有效热浪日只计入其所在的自然年。
    for j = 1:nt
        daily = ts(:,:,yr == years(j));
        annual{2}(:,:,j) = mean(daily,3,'omitnan');
        annual{6}(:,:,j) = sum(~isnan(daily),3);
    end
    if nargout > 1
        avg{2} = mean(ts,3,'omitnan');
        avg{6} = sum(annual{6},3) / nt;
    end
    % 只遍历本时段至少发生过一次热浪的格点。每段连续的有效日对应原函数中的一场事件。
    [xs,ys] = find(any(annual{6} > 0,3));
    for i = 1:numel(xs)
        ix = xs(i); iy = ys(i);
        series = reshape(ts(ix,iy,:),[],1);
        bw = bwconncomp(~isnan(series));
        events = bw.PixelIdxList;
        startYear = yr(cellfun(@min,events));
        endYear = yr(cellfun(@max,events));
        duration = cellfun(@numel,events);
        cumulative = cellfun(@(idx) sum(series(idx)),events);
        if nargout > 1
            avg{1}(ix,iy) = numel(events) / nt;
            avg{4}(ix,iy) = mean(cumulative);
            avg{5}(ix,iy) = mean(duration);
        end
        % 保留原函数对 Frequency、CumInt、Duration 的规则，跨年事件在起止年分别参与统计。
        for j = 1:nt
            use = startYear == years(j) | endYear == years(j);
            annual{1}(ix,iy,j) = nnz(use);
            if any(use)
                annual{4}(ix,iy,j) = mean(cumulative(use));
                annual{5}(ix,iy,j) = mean(duration(use));
            end
        end
    end
end

function [trend,significant] = grid_trend(annual,years,hasEvent,isMaxInt)
% 图 2 逐格普通最小二乘回归。斜率单位为各指标单位/年，黑点依据斜率的 95% 置信区间判定。
    trend = nan(size(hasEvent)); significant = nan(size(hasEvent));
    if isMaxInt
        hasEvent = any(isfinite(annual),3);   % MaxInt 独立按事件表筛选，避免其他指标的掩膜影响峰值
    end
    [xs,ys] = find(hasEvent);
    t = years(:) - years(1) + 1;             % 与原回归的 1:27 一致
    X = [ones(numel(t),1) t];
    for i = 1:numel(xs)
        ix = xs(i); iy = ys(i);
        z = reshape(annual(ix,iy,:),[],1);
        if isMaxInt
            % 与第三篇一致，至少有 3 个有效年份才拟合。缺年保留真实间隔，常数序列不显著。
            good = isfinite(z);
            values = z(good);
            if numel(values) < 3
                continue
            end
            if all(values == values(1))
                trend(ix,iy) = 0;
                significant(ix,iy) = 0;
                continue
            end
            [b,bint] = regress(values,X(good,:),0.05);
            significant(ix,iy) = double(bint(2,1) > 0 || bint(2,2) < 0);
        else
            [b,bint] = regress(z,X);
            significant(ix,iy) = double(bint(2,1)*bint(2,2) >= 0);   % 沿用其余五项原判断
        end
        trend(ix,iy) = b(2);
    end
end

function fig = plot_maps(Lon,Lat,data,limits,labels,sig,style)
% Figure 1 为多年平均，Figure 2 为线性趋势。仅图 2 输入显著性标记。
    fig = figure('Position',style.mapPosition,'Color','w');
    tiledlayout(2,3,'TileSpacing','tight','Padding','loose');
    [Lon2,Lat2] = meshgrid(Lon,Lat);
    letters = 'abcdef';
    for k = 1:6
        nexttile
        % m_map 投影必须在每个子图单独设置。格点场由 lon × lat 转为 lat × lon 后再画。
        m_proj('mercator','lon',style.mapLon,'lat',style.mapLat);
        m_pcolor(Lon,Lat,data{k}.');
        shading interp
        hold on
        m_gshhs_l('patch',[0.7 0.7 0.7],'edgecolor','k','linewidth',1);
        m_grid('linestyle','none','box','on','tickdir','in','fontsize',style.tickSize,'fontname',style.font, ...
               'xtick',style.xtick,'linewidth',style.frameWidth);
        colormap(m_colmap('diverging',32));
        caxis(limits(k,:));             % 每个子图独立设置 colorbar 范围
        cb = colorbar('southoutside'); % colorbar 紧贴子图下方
        cb.FontName = style.font; cb.FontSize = style.tickSize; cb.LineWidth = style.barWidth;
        % 保留第二篇论文的两个上升流区域，南海西部用红框，吕宋用黑框。
        r = style.wscs;
        m_line(r([1 2 2 1 1]),r([3 3 4 4 3]),'color','r','linewidth',style.boxWidth);
        r = style.luzon;
        m_line(r([1 2 2 1 1]),r([3 3 4 4 3]),'color','k','linewidth',style.boxWidth);
        if ~isempty(sig)
            mask = sig{k}.' == 1;
            if any(mask(:))
                m_plot(Lon2(mask),Lat2(mask),'.k','markersize',style.dotSize);
            end
        end
        % 子图序号18号加粗，标题16号正常字体
        title(['{\fontsize{18}\bf ' letters(k) '}  {\fontsize{16}\rm ' labels{k} '}'], ...
            'FontName','Times New Roman','FontWeight','normal','Interpreter','tex');
        hold off
    end
end

function fig = plot_series(years,regional,labels,nboot,style)
% 逐年区域平均值绘制黑色折线。红色虚线为线性拟合，MK 检验沿用原脚本的 mk_test。
    fig = figure('Color','w','Position',style.tsPosition);
    tiledlayout(2,3,'TileSpacing','tight','Padding','loose');
    letters = 'abcdef';
    for k = 1:6
        ts = regional(:,k);
        [yFit,trend,trendStd,pValue] = regional_trend(years,ts,nboot);
        nexttile
        hold on
        plot(years,ts,'k-o','LineWidth',style.curveWidth,'MarkerSize',4);
        plot(years,yFit,'r--','LineWidth',style.fitWidth);
        % 单独调整图3c的Y轴范围和刻度
        if k == 3
            ylim([5 25]);
            yticks(5:5:25);
        end
        grid on
        box on
        % 设置图3的X、Y轴刻度字体、字号和外框线宽
        set(gca,'FontName','Times New Roman','FontSize',16,'FontWeight','bold','LineWidth',2);
        % 子图序号加粗，标题及单位正常字体，允许在图窗编辑器中自由调整字号
        title(['{\bf ' letters(k) '}  ' labels{k}], ...
            'FontName','Times New Roman','FontSize',30,'FontWeight','normal','Interpreter','tex');
        % 分别标明 mk_test 返回的十年趋势和线性斜率的 Bootstrap 标准差，保留原有两项数值。
        if isfinite(trend)
            label = sprintf('Trend = %.2f \\pm %.2f /decade',trend,trendStd);
            text(0.03,0.96,label,'Units','normalized','VerticalAlignment','top','Color','r', ...
                'FontSize',style.noteSize,'FontName',style.font,'Interpreter','tex');
            % p 值规则沿用原图，斜体显示 p。
            if pValue < 0.01
                pStr = '{\it p} < 0.01';
            elseif pValue < 0.05
                pStr = '{\it p} < 0.05';
            else
                pStr = sprintf('{\\it p} = %.3f',pValue);
            end
            text(0.03,0.82,pStr,'Units','normalized','VerticalAlignment','top','FontSize',style.noteSize, ...
                'FontName',style.font,'Interpreter','tex');
        end       
        hold off
    end
end

function [yFit,trend,trendStd,pValue] = regional_trend(years,ts,nboot)
% 线性拟合、MK 检验和成对 Bootstrap。某年若全区都无有效样本，折线在该年留空。
    good = isfinite(ts);
    t = years(good); z = ts(good);
    n = numel(t);
    yFit = nan(size(years)); trend = NaN; trendStd = NaN; pValue = NaN;
    if n < 3
        return
    end
    p = polyfit(t,z,1);
    yFit = polyval(p,years);
    result = mk_test(z);
    trend = result.slope_decade;
    pValue = result.p;
    if any(diff(t) > 1)
        % mk_test 默认相邻记录相隔一年。若区域序列缺年，按真实年份间隔计算 Sen 斜率。
        [i,j] = find(triu(true(n),1));
        trend = 10 * median((z(j)-z(i)) ./ (t(j)-t(i)));
    end
    % 原脚本的 Bootstrap 对年份和观测值成对重采样，标准差对应最小二乘线性斜率。
    slopes = nan(nboot,1);
    for b = 1:nboot
        idx = randi(n,n,1);
        if all(t(idx) == t(idx(1)))
            continue
        end
        pBoot = polyfit(t(idx),z(idx),1);
        slopes(b) = pBoot(1)*10;
    end
    trendStd = std(slopes,'omitnan');
end
