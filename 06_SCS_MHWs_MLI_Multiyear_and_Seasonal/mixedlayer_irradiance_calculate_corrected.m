%% 南海逐日混合层平均辐照度（1998–2024，0.25°）
% 输出维度为纬度 × 经度 × 日期。
clc; clear; close all;

%% 输入文件和月平均图设置
dataDir = pwd;                       % 输入数据目录
outFile = fullfile(dataDir,'Ibar1998_2024_corrected.mat');
time = datetime(1998,1,1):caldays(1):datetime(2024,12,31);
% MLD 和 PAR 的经纬度均升序，第一维为纬度。
kdLonFirst = false;                  % Kdpar 第一维为经度时取 true
kdLatDescending = false;             % Kdpar 纬度递减时取 true
showMap = true;                      % 绘制月平均图
plotYear = 2003;
plotMonth = 1;
lonLim = [105 125];
latLim = [0 25];
colorLim = [];                       % 空数组表示自动设置色标
fontName = 'Times New Roman';
fontSize = 16;
frameWidth = 2;

%% 读取 MLD、PAR 和 Kdpar
load(fullfile(dataDir,'sst_Lon_Lat.mat'),'Lon','Lat');
load(fullfile(dataDir,'mld1998_2024_0.25.mat'),'MLD');
load(fullfile(dataDir,'PAR1998_2024_0.25.mat'),'PAR');
load(fullfile(dataDir,'KDpar1998_2024_0.25.mat'),'Kdpar');
assert(isvector(Lon) && isvector(Lat) && all(diff(Lon(:)) > 0) && all(diff(Lat(:)) > 0), ...
    'Lon 和 Lat 应为严格升序向量，请核对坐标和数据方向。');

% 将 Kdpar 的维度和纬度方向与 MLD 对齐。
if kdLonFirst
    Kdpar = permute(Kdpar,[2 1 3]);
end
if kdLatDescending
    Kdpar = flip(Kdpar,1);
end
expectedSize = [numel(Lat) numel(Lon) numel(time)];
assert(isequal(size(MLD),size(PAR),size(Kdpar),expectedSize), ...
    'MLD、PAR 和 Kdpar 均应为 %d × %d × %d（纬度 × 经度 × 日期）。',expectedSize(1),expectedSize(2),expectedSize(3));

%% 混合层内的垂向平均
% 剔除非正水深、非正衰减系数及负 PAR，保留零辐射。
MLD = single(MLD);                   % 混合层深度（m），向下为正
Kdpar = single(Kdpar);               % PAR 漫射衰减系数（m^-1）
PAR = single(PAR);                   % 海表 PAR（mol photons m^-2 d^-1）
MLD(~isfinite(MLD) | MLD <= 0) = NaN;
Kdpar(~isfinite(Kdpar) | Kdpar <= 0) = NaN;
PAR(~isfinite(PAR) | PAR < 0) = NaN;

% 假设混合层内 Kdpar 为常数，按 Lambert-Beer 定律对深度积分。
% 光学深度 tau = Kdpar × MLD，Ibar = PAR × (1 - exp(-tau)) / tau。
% 用 expm1 减小光学深度接近零时的舍入误差。
tau = Kdpar .* MLD;
Ibar = PAR .* (-expm1(-tau) ./ tau);
clear tau Kdpar MLD

%% 检查辐照度范围并保存
% 在同一组有效格点上比较 Ibar 和海表 PAR。
valid = isfinite(Ibar);
assert(any(valid,'all'),'没有有效的 Ibar，请检查输入数据和缺测值。');
assert(~any(Ibar < 0 | Ibar > PAR + 4 .* eps(PAR),'all'),'Ibar 超出物理范围，请检查输入数据。');
fprintf('有效格点日数量为 %d，海表 PAR 均值为 %.3f，Ibar 均值为 %.3f。\n', ...
    nnz(valid),mean(PAR(valid),'double'),mean(Ibar(valid),'double'));
clear valid PAR
save(outFile,'Ibar','Lon','Lat','-v7.3');
fprintf('已保存 %s\n',outFile);

%% 月平均辐照度分布
if showMap
    idx = year(time) == plotYear & month(time) == plotMonth;
    assert(any(idx),'预览月份超出数据范围，请检查 plotYear 和 plotMonth。');
    IbarMean = mean(Ibar(:,:,idx),3,'omitnan');
    figure('Color','w','Position',[100 100 900 800],'Name',sprintf('Ibar %04d-%02d',plotYear,plotMonth));
    m_proj('miller','lon',lonLim,'lat',latLim);
    m_pcolor(Lon(:).',Lat(:),IbarMean);
    shading interp
    m_gshhs_l('patch',[0.7 0.7 0.7],'EdgeColor','k','LineWidth',1.5);
    m_grid('linestyle','none','box','on','tickdir','in','linewidth',frameWidth,'fontname',fontName,'fontsize',fontSize);
    if exist('nclCM','file')
        colormap(nclCM(156,20));
    else
        colormap(parula(20));
    end
    if ~isempty(colorLim)
        clim(colorLim);
    end
    cb = colorbar('southoutside');
    cb.FontName = fontName;
    cb.FontSize = fontSize;
    cb.Label.String = 'Mixed-layer averaged irradiance (mol photons m^{-2} d^{-1})';
    cb.Label.FontName = fontName;
    cb.Label.FontSize = fontSize;
end
