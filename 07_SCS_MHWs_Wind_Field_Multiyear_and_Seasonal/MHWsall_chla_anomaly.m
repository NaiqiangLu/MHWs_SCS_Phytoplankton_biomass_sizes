%% 热浪期间的 Chl-a 异常（1998–2024）
clear;clc;close all;

load  Chla_19982024_interp025.mat
chla_full(chla_full< 0)=nan;
chla_full = permute(chla_full,[2 1 3]);

load Chla_clim.mat
climchla=permute(climchla,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mChla = squeeze(climchla(:,:,loc_plot));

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

VChla = nan(size(chla_full,1),size(chla_full,2));
RChla = nan(size(chla_full,1),size(chla_full,2));
SigMask   = nan(size(chla_full,1),size(chla_full,2));

% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    vchla = nan(size(period_mhw,1),1);
    rchla = nan(size(period_mhw,1),1);
    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_chla = squeeze(chla_full(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_chla = squeeze(mChla(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        mhw_chla(mhw_chla< 0)  = NaN;
        clim_chla(clim_chla< 0)= NaN;

        % 每场热浪只对事件内有观测的日期求平均。
        vchla(loc) = nanmean(log10(mhw_chla) - log10(clim_chla));  % 对数浓度之差

        rchla(loc) = nanmean(((mhw_chla - clim_chla)./clim_chla).*100);
    end

    % 同一格点的各次有效事件等权平均。
    VChla(loc_here(1),loc_here(2)) =nanmean(vchla);

    RChla(loc_here(1),loc_here(2))= nanmean(rchla);

    if sum(~isnan(vchla)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(vchla,0,'Alpha',0.05);

        if h==1
            SigMask_val(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_val(loc_here(1),loc_here(2)) = 0;
        end
    end

    if sum(~isnan(rchla)) > 1
        [h,p] = ttest(rchla,0,'Alpha',0.05);

        if h==1
            SigMask_per(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_per(loc_here(1),loc_here(2)) = 0;
        end
    end

end

toc

%% 相对异常（%）
tic
figure('Position',[200,200,1000,900],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon, Lat, RChla', 100, 'linestyle', 'none');
shading interp
hold on;
[i, j] = find(SigMask_per==1);
m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');

colormap(mycols(3));
caxis([-50,  50]);

% cb = colorbar;
% set(cb,'YTick',-50:10:50);
% set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k');
% set(get(cb,'ylabel'),'string','Chl-a anomaly','FontSize',18,'FontName','Times New Roman');
% title(cb,'(%)','FontSize',18,'FontName','Times New Roman');
% title('Chl-a Anomaly during MHWs','FontSize',18,'FontWeight','bold');
toc

%% log10 Chl-a 异常
tic
figure('Position',[200,200,1000,900],'Resize','off','Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);
m_contourf(Lon, Lat, VChla', 80, 'linestyle', 'none');
shading interp
hold on;
[i, j] = find(SigMask_val==1);
m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',16,...
    'xtick',106:5:123,'ytick',0:5:25,'fontname','times');

colormap(m_colmap('diverging',20));
caxis([-0.3,  0.3]);

cb = colorbar;
set(cb,'YTick',-0.3:0.1:0.3);
set(cb,'location','eastoutside','linewidth',1.5,'fontsize',16,'edgecolor','k');
set(get(cb,'ylabel'),'string','log_{10}mg m^{-3}','FontSize',28,'FontName','Times New Roman');
% title(cb,'(%)','FontSize',18,'FontName','Times New Roman');
title('Chl-a Anomaly during MHWs','FontSize',18,'FontWeight','bold');
toc
