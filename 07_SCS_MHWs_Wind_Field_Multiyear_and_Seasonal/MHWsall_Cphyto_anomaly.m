%% 热浪期间的 Cphyto 异常（1998–2024）
clear;clc;close all;

load Cphyto_025.mat
Cphyto(Cphyto< 0)=nan;
Cphyto = permute(Cphyto,[2 1 3]);

load climCphyto.mat
Cphyto_clim=permute(Cphyto_clim,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mCphyto = squeeze(Cphyto_clim(:,:,loc_plot));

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

VCphyto = nan(size(Cphyto,1),size(Cphyto,2));
RCphyto = nan(size(Cphyto,1),size(Cphyto,2));
SigMask = nan(size(Cphyto,1),size(Cphyto,2));

% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    vcphyto = nan(size(period_mhw,1),1);
    rcphyto = nan(size(period_mhw,1),1);
    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_cpyto = squeeze(Cphyto(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_cpyto = squeeze(mCphyto(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        mhw_cpyto(mhw_cpyto< 0)  = NaN;
        clim_cpyto(clim_cpyto< 0)= NaN;

        % 每场热浪只对事件内有观测的日期求平均。
        vcphyto(loc) = nanmean(mhw_cpyto - clim_cpyto);
        rcphyto(loc) = nanmean(((mhw_cpyto - clim_cpyto)./clim_cpyto).*100);
    end

    % 同一格点的各次有效事件等权平均。
    VCphyto(loc_here(1),loc_here(2)) =nanmean(vcphyto);

    RCphyto(loc_here(1),loc_here(2))= nanmean(rcphyto);

    if sum(~isnan(rcphyto)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(rcphyto,0,'Alpha',0.05);

        if h==1
            SigMask(loc_here(1),loc_here(2)) = 1;
        else
            SigMask(loc_here(1),loc_here(2)) = 0;
        end
    end

end
toc

%% Cphyto 相对异常（%）
tic
figure('Position',[200,200,1000,900],'Color','w');

m_proj('equidistant','lon',[105 123],'lat',[0 25]);

m_contourf(Lon, Lat, RCphyto', 100, 'linestyle', 'none');
shading interp;
hold on;
[i, j] = find(SigMask==1);
m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(mycols(3));
caxis([-50 , 50]);
% cb = colorbar('southoutside');
% set(cb,'YTick',-40:10:40);
% set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k');
% set(get(cb,'ylabel'),'string','Cphyto anomaly(%)','FontSize',20,'FontName','Times New Roman');
% title(cb,'(%)','FontSize',18,'FontName','Times New Roman');  %右侧colorbar可用这种展示
% title('Cphyto Anomaly during MHWs','FontSize',18,'FontWeight','bold');
toc

%% Cphyto 绝对异常
% tic
% figure('Position',[200,200,900,800]);
% m_proj('equidistant','lon',[105 123],'lat',[0 25]);
% m_contourf(Lon, Lat, VCphyto', 100, 'linestyle', 'none');
% shading interp;
% hold on;
% [i, j] = find(SigMask==1);
% m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');
% m_gshhs_i('linewidth', 1.5, 'color', 'k');
% m_gshhs_i('patch', [.7 .7 .7]);
% m_grid('linestyle','none','linewidth',1,'fontsize',16,...
%     'xtick',106:5:123,'ytick',0:5:25);
% colormap(nclCM(236,18));
% caxis([-15 , 15]);
% cb = colorbar('southoutside');
% % set(cb,'YTick',-40:10:40);
% set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k');
% set(get(cb,'ylabel'),'string','Cphyto anomaly (mg m^{-3})','FontSize',20,'FontName','Times New Roman');
% % title(cb,'(%)','FontSize',18,'FontName','Times New Roman');
% title('Cphyto Anomaly during MHWs','FontSize',18,'FontWeight','bold');
% toc
