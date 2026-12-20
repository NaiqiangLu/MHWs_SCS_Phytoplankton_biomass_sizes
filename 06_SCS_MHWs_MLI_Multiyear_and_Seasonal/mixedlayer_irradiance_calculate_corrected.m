%% 1998–2024 年南海逐日混合层平均辐照度 Ibar（0.25°）
% 输出沿用第二篇论文的 Lat × Lon × time 顺序，后续异常脚本会再交换前两维。
% 计算只需 MATLAB。预览地图使用 m_map，配色优先使用 nclCM。
clc; clear; close all;

%% 1. 文件与参数
dataDir = pwd;                       % 四个输入 MAT 文件所在目录，默认 MATLAB 当前文件夹
outFile = fullfile(dataDir,'Ibar1998_2024_corrected.mat');  % 保留旧版结果，便于对照
time = datetime(1998,1,1):caldays(1):datetime(2024,12,31);
% MLD 和 PAR 应为纬度 × 经度 × 日期，经纬度均升序。
% 默认沿用原脚本实际读取的 Kdpar 排列。请按 Kdpar 本身的存储顺序设置，
% 不要根据早期 Kd490 文件的排列重复转置或翻转。
kdLonFirst = false;                  % 仅当 Kdpar 为经度 × 纬度 × 日期时设为 true
kdLatDescending = false;             % 仅当 Kdpar 纬度从北向南递减时设为 true
% -------------------- 月平均预览图设置 --------------------
showMap = true;                      % 仅重算并保存数据时可设为 false
plotYear = 2003;
plotMonth = 1;
lonLim = [105 125];
latLim = [0 25];
colorLim = [];                       % 自动色标，固定范围时可设为 [0 40]
fontName = 'Times New Roman';
fontSize = 16;
frameWidth = 2;

%% 2. 读取数据并核对网格大小和天数
load(fullfile(dataDir,'sst_Lon_Lat.mat'),'Lon','Lat');
load(fullfile(dataDir,'mld1998_2024_0.25.mat'),'MLD');
load(fullfile(dataDir,'PAR1998_2024_0.25.mat'),'PAR');
load(fullfile(dataDir,'KDpar1998_2024_0.25.mat'),'Kdpar');
assert(isvector(Lon) && isvector(Lat) && all(diff(Lon(:)) > 0) && all(diff(Lat(:)) > 0), ...
    'Lon 和 Lat 应为严格升序向量，请核对坐标和数据方向。');

% 先将纬度放在第 1 维，再按需将纬度改为升序。
if kdLonFirst
    Kdpar = permute(Kdpar,[2 1 3]);
end
if kdLatDescending
    Kdpar = flip(Kdpar,1);
end
% 方形网格仅凭大小无法识别经纬度互换。三套数据应逐格同位、逐日对应且没有缺日。
expectedSize = [numel(Lat) numel(Lon) numel(time)];
assert(isequal(size(MLD),size(PAR),size(Kdpar),expectedSize), ...
    'MLD、PAR 和 Kdpar 均应为 %d × %d × %d（纬度 × 经度 × 日期）。',expectedSize(1),expectedSize(2),expectedSize(3));

%% 3. 计算混合层平均辐照度
% 沿用原数据的有效值约定，非正水深、非正衰减系数和负 PAR 视为缺测，保留 PAR = 0。
MLD = single(MLD);                   % 混合层深度（m），从海表向下为正
Kdpar = single(Kdpar);               % PAR 漫射衰减系数（m^-1）
PAR = single(PAR);                   % 海表日 PAR（mol photons m^-2 d^-1）
MLD(~isfinite(MLD) | MLD <= 0) = NaN;
Kdpar(~isfinite(Kdpar) | Kdpar <= 0) = NaN;
PAR(~isfinite(PAR) | PAR < 0) = NaN;

% 根据光衰减定律 Kdpar 在混合层内不随深度变化，I(z) = PAR * exp(-Kdpar * z)。
% 从海表 z = 0 积分到 z = MLD，再除以 MLD，得到垂向平均值：
% Ibar = PAR * (1 - exp(-tau)) / tau，其中 tau = Kdpar * MLD 为无量纲光学深度。
% -expm1(-tau) 等于 1 - exp(-tau)，可减少 tau 很小时相减造成的精度损失。
tau = Kdpar .* MLD;
Ibar = PAR .* (-expm1(-tau) ./ tau);
clear tau Kdpar MLD

%% 4. 检查并保存逐日结果
% 在相同有效样本上比较海表 PAR 与混合层平均值。允许单精度舍入误差。
valid = isfinite(Ibar);
assert(any(valid,'all'),'没有有效的 Ibar，请检查输入数据和缺测值。');
assert(~any(Ibar < 0 | Ibar > PAR + 4 .* eps(PAR),'all'),'Ibar 超出物理范围，请检查输入数据。');
fprintf('有效格点日数量为 %d，海表 PAR 均值为 %.3f，Ibar 均值为 %.3f。\n', ...
    nnz(valid),mean(PAR(valid),'double'),mean(Ibar(valid),'double'));
clear valid PAR
% 保留原输出变量名和维度。更新下游分析时，请用此文件重新计算逐日气候态。
save(outFile,'Ibar','Lon','Lat','-v7.3');
fprintf('已保存 %s\n',outFile);

%% 5. 预览指定月份的平均值，保留工作区内完整的逐日 Ibar
if showMap
    idx = year(time) == plotYear & month(time) == plotMonth;
    assert(any(idx),'预览月份超出数据范围，请检查 plotYear 和 plotMonth。');
    IbarMean = mean(Ibar(:,:,idx),3,'omitnan');
    figure('Color','w','Position',[100 100 900 800],'Name',sprintf('Ibar %04d-%02d',plotYear,plotMonth));
    m_proj('miller','lon',lonLim,'lat',latLim);
    m_pcolor(Lon(:).',Lat(:),IbarMean);    % 行对应纬度，列对应经度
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
