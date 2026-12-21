%% 热浪期间的风应力旋度异常（1998–2024）
clear;clc;close all;

load UI&curl1998-2024.mat
load UI_Curl_clim1998_2024.mat

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');

mCurl = squeeze(Curl_clim(:,:,loc_plot));

%% 根据逐日 SST 识别热浪
load sst_19822025.mat
tic
[MHW,smclim,m90,mhw_ts]=detect(sst_full,datenum(1982,1,1):datenum(2025,12,31),...
    datenum(1995,1,1),datenum(2024,12,31),...
    datenum(1998,1,1),datenum(2024,12,31),'Threshold',0.9);
toc

%% 逐格统计各次热浪的平均异常
tic

mhw = MHW{:,:};

VCurl = nan(size(curl,1),size(curl,2));
SigMask_val   = nan(size(curl,1),size(curl,2));

% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    vcurl = nan(size(period_mhw,1),1);

    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_curl = squeeze(curl(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_curl = squeeze(mCurl(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        % 每场热浪只对事件内有观测的日期求平均。
        vcurl(loc) = nanmean(mhw_curl - clim_curl);

    end

    % 同一格点的各次有效事件等权平均。
    VCurl(loc_here(1),loc_here(2)) =nanmean(vcurl);

    if sum(~isnan(vcurl)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(vcurl,0,'Alpha',0.05);

        if h==1
            SigMask_val(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_val(loc_here(1),loc_here(2)) = 0;
        end
    end

end
toc

VCurl=VCurl./1e-6;

%% 越南近岸风应力旋度异常
tic
figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);

m_contourf(Lon, Lat, VCurl', 80, 'linestyle', 'none');
shading interp

hold on;
[i, j] = find(SigMask_val==1);
m_scatter(Lon(i), Lat(j), 2.5, 'k', 'filled');

hold on
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1,'fontsize',16,...
    'xtick',106:3:123,'ytick',0:3:25);

colormap(m_colmap('diverging',20));
caxis([-0.35, 0.35]);

cb = colorbar("southoutside");
set(cb,'linewidth',1,'fontsize',16,'edgecolor','k');
set(get(cb,'ylabel'),'string','Wind stress curl anomalies (10^{-6} N m^{-3})','FontSize',18,'FontName','Times New Roman');

title('Wind stress curl anomalies during MHWs.','fontname','times','fontsize',18,'FontWeight','bold');
toc

%% 吕宋近岸风应力旋度异常
tic
figure('Position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[116 123],'lat',[15 24]);
m_contourf(Lon, Lat, VCurl', 80, 'linestyle', 'none');
shading interp

hold on;
[i, j] = find(SigMask_val==1);
m_scatter(Lon(i), Lat(j), 2.5, 'k', 'filled');

hold on
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1,'fontsize',16,...
    'xtick',106:3:123,'ytick',0:3:25);

colormap(m_colmap('diverging',20));
caxis([-0.6, 0.6]);

cb = colorbar("southoutside");
set(cb,'linewidth',1,'fontsize',16,'edgecolor','k');
set(get(cb,'ylabel'),'string','Wind stress curl anomalies (10^{-6} N m^{-3})','FontSize',18,'FontName','Times New Roman');

title('Wind stress curl anomalies during MHWs.','fontname','times','fontsize',18,'FontWeight','bold');
toc
