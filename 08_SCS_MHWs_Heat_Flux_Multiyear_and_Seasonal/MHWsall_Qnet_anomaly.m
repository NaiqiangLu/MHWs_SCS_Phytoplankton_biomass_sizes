%% 热浪期间的净热通量异常（1998–2024）
clear;clc;close all;

load Qnet_interp025_1998_2024.mat
Qnet = permute(Qnet,[2 1 3]);

load Clim_Qnet_SSR_STR_SLHF_SSHF.mat
Qnet_clim=permute(Qnet_clim,[2,1,3]);

studytime=datenum(1998,1,1):datenum(2024,12,31);
period_plot_v=datevec(studytime);
period_unique=datevec(datenum(2016,1,1):datenum(2016,12,31));
% 按月、日匹配 366 天气候态，闰日单独对应。
[~,loc_plot]=ismember(period_plot_v(:,2:3),period_unique(:,2:3),'rows');
mQnet = squeeze(Qnet_clim(:,:,loc_plot));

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

VQnet = nan(size(Qnet,1),size(Qnet,2));
SigMask_val   = nan(size(Qnet,1),size(Qnet,2));
% 事件表第 8、9 列为格点索引。
loc_full = unique(mhw(:,8:9),'rows');

for m = 1:size(loc_full,1)

    loc_here = loc_full(m,:);

    mhw_here = mhw(mhw(:,8)==loc_here(1) & mhw(:,9)==loc_here(2),:);

    period_mhw = [datenum(num2str(mhw_here(:,1)),'yyyymmdd'), ...
                  datenum(num2str(mhw_here(:,2)),'yyyymmdd')];

    vqnet = nan(size(period_mhw,1),1);
    for loc = 1:size(period_mhw,1)

        mhw_time = period_mhw(loc,1):period_mhw(loc,2);

        mhw_qnet = squeeze(Qnet(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        clim_qnet = squeeze(mQnet(loc_here(1),loc_here(2), ...
            mhw_time - datenum(1998,1,1) + 1));

        % 每场热浪只对事件内有观测的日期求平均。
        vqnet(loc) = nanmean(mhw_qnet - clim_qnet);

    end

    % 同一格点的各次有效事件等权平均。
    VQnet(loc_here(1),loc_here(2)) =nanmean(vqnet);

    if sum(~isnan(vqnet)) > 1
        % 以各次事件的异常为样本，检验均值是否为零。
        [h,p] = ttest(vqnet,0,'Alpha',0.05);

        if h==1
            SigMask_val(loc_here(1),loc_here(2)) = 1;
        else
            SigMask_val(loc_here(1),loc_here(2)) = 0;
        end
    end

end
toc

%% 净热通量异常分布
tic
figure('Position',[200,200,900,800],'Color','w');

m_proj('equidistant','lon',[105 123],'lat',[0 25]);

m_contourf(Lon,Lat,VQnet',80,'linestyle','none');
shading flat

hold on

contour_levels = -25:25:50;

m_contour(Lon,Lat,VQnet',contour_levels,...
    'LineColor','k',...
    'LineWidth',0.8);

[i,j]=find(SigMask_val==1);
m_scatter(Lon(i),Lat(j),3,'k','filled');

m_gshhs_i('linewidth',1.5,'color','k');
m_gshhs_i('patch',[0.7 0.7 0.7]);

m_grid('linestyle','none',...
       'linewidth',1.5,...
       'fontsize',20,...
       'xtick',107:5:123,...
       'ytick',0:5:25,...
       'fontname','times');

colormap(nclCM(130,14));

caxis([-25  55]);

cb=colorbar('southoutside');

set(cb,'linewidth',1.5,...
       'fontsize',16,...
       'edgecolor','k');

ylabel(cb,'Qnet (W m^{-2})',...
       'FontSize',18,...
       'FontName','Times New Roman');

drawnow

pos = cb.Position;

for k = 2:14
    x = pos(1)+(k-1)/14*pos(3);

    annotation('line',...
        [x x],...
        [pos(2) pos(2)+pos(4)],...
        'Color','k',...
        'LineWidth',0.8);
end
