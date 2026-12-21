%% 热浪期间的 Cphyto/Chl-a 异常（1998–2024）
clear;clc;close all;

load  cellpigment_025.mat
cellpig = permute(cellpig,[2 1 3]);

load  climCellpig.mat
cellpig_clim=permute(cellpig_clim,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mCellpig = squeeze(cellpig_clim(:,:,loc_plot));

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

VCellpig = nan(size(cellpig,1),size(cellpig,2));
RCellpig = nan(size(cellpig,1),size(cellpig,2));
SigMask = nan(size(cellpig,1),size(cellpig,2));

% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    vcellpig = nan(size(period_mhw,1),1);
    rcellpig = nan(size(period_mhw,1),1);
    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_cellpig = squeeze(cellpig(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_cellpig = squeeze(mCellpig(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        % 每场热浪只对事件内有观测的日期求平均。
        vcellpig(loc) = nanmean(mhw_cellpig - clim_cellpig);
        rcellpig(loc) = nanmean(((mhw_cellpig - clim_cellpig)./clim_cellpig).*100);
    end

    % 同一格点的各次有效事件等权平均。
    VCellpig(loc_here(1),loc_here(2)) =nanmean(vcellpig);

    RCellpig(loc_here(1),loc_here(2))= nanmean(rcellpig);

    if sum(~isnan(vcellpig)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(vcellpig,0,'Alpha',0.05);

        if h==1
            SigMask(loc_here(1),loc_here(2)) = 1;
        else
            SigMask(loc_here(1),loc_here(2)) = 0;
        end
    end

end
toc

%% 碳与叶绿素比值的异常
figure('position',[200,200,1000,900],'Color','w');
m_proj('equidistant','lon',[105 123],'lat',[0 25]);

m_contourf(Lon, Lat, VCellpig', 100, 'linestyle', 'none');
shading interp;
hold on;
[i, j] = find(SigMask==1);
m_scatter(Lon(i), Lat(j), 3, 'k', 'filled');
m_gshhs_i('linewidth', 1.5, 'color', 'k');
m_gshhs_i('patch', [.7 .7 .7]);
m_grid('linestyle','none','linewidth',1.5,'fontsize',20,'xtick',[107:5:123],'ytick',[0:5:25],'fontname','times');
colormap(nclCM(160, 18));
caxis([-25 , 25]);
% cb = colorbar('southoutside');
% set(cb,'linewidth',1.5,'fontsize',16,'edgecolor','k');
% set(get(cb,'ylabel'),'string','θ anomaly (mgC (mg Chl-a)^{-1})','FontSize',24,'FontName','Times New Roman');
% title(cb,'(%)','FontSize',18,'FontName','Times New Roman');
% title('cellular pigmentation(θ) Anomaly during MHWs','FontSize',18);
