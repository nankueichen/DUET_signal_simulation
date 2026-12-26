function duet_figures(structural, dynamic, sweep, s, d, folder)
%DUET_FIGURES  Plot predictions only. No participant images are required.

labels = {'CSF','Gray matter','White matter','Arterial blood','Venous blood'};
orange = [0.79 0.28 0.04];
blue = [0.00 0.40 0.67];
teal = [0.00 0.47 0.42];
ink = [0.07 0.19 0.28];

% Figure S1. Separate the two echoes on a log axis so the smallest
% PSIF values are visible. Order the pools by PSIF magnitude.
fig = new_figure();
ax = axes(fig,'Position',[0.23 0.59 0.72 0.29]);
order = [1 4 2 3 5];
set(ax,'XScale','log','XLim',[0.006 42],'XTick',[0.01 0.1 1 10], ...
    'XTickLabel',{'0.01','0.1','1','10'})
plot_echoes(ax, dynamic.FISP_pct_M0(order), dynamic.PSIF_pct_M0(order), ...
    labels(order), orange, blue, ink)
xlabel(ax,'Magnitude (% of M_0)')
b = d.q^2 * (d.TR - d.width/3);
heading(fig,0.927,sprintf('A   Dynamic DUET     |     TR = %g ms,   b = %g s/mm²', ...
    d.TR*1000,round(b,2)),ink)

ax = axes(fig,'Position',[0.14 0.10 0.81 0.265]);
plot(ax,sweep.T2_ms,sweep.PSIF_pct_M0,'Color',teal,'LineWidth',2)
set(ax,'XLim',[40 250],'XTick',40:30:250,'YGrid','on')
format_axes(ax,ink)
ylabel(ax,'PSIF (% of M_0)')
xlabel(ax,'Blood T_2 (ms)')
heading(fig,0.426,'B   Sensitivity of PSIF to blood T_2',ink)
note = sprintf('Stationary spins,  T_1 = %.2f s,  D = %.1f × 10^{-3} mm^2/s', ...
    sweep.T1_ms(1)/1000,1000*sweep.D_mm2_s(1));
annotation(fig,'textbox',[0.054 0.377 0.90 0.045],'String',note, ...
    'Color',ink,'EdgeColor','none','FontSize',10,'Margin',0)
save_figure(fig,folder,'Figure_S1_dynamic')

% Show the distinction between normalization by each pool's M0 and
% normalization by CSF in the same echo. Blood PD is unspecified.
fig = new_figure();
ax = axes(fig,'Position',[0.23 0.59 0.72 0.29]);
plot_echoes(ax, structural.FISP_pct_M0, structural.PSIF_pct_M0, ...
    labels, orange, blue, ink)
xlim(ax,[0 1.12*max(structural.FISP_pct_M0)])
xlabel(ax,'Magnitude (% of each pool''s M_0)')
heading(fig,0.927,sprintf('A   Structural DUET     |     TR = %g ms,   flip angle = %g°', ...
    s.TR*1000,s.flip_deg),ink)

ax = axes(fig,'Position',[0.23 0.10 0.72 0.26]);
show = isfinite(structural.relative_PD) & structural.pool ~= "CSF";
plot_echoes(ax, structural.FISP_pct_CSF(show), structural.PSIF_pct_CSF(show), ...
    labels(show), orange, blue, ink)
xlim(ax,[0 1.15*max(structural.FISP_pct_CSF(show))])
xlabel(ax,'Tissue signal (% of CSF in the same echo)')
heading(fig,0.419,'B   Tissue signal relative to CSF after proton density scaling',ink)
save_figure(fig,folder,'Structural_predictions')
end

function fig = new_figure()
fig = figure('Visible','off','Color','w','Units','inches', ...
    'Position',[1 1 7.5 6.5],'InvertHardcopy','off');
end

function plot_echoes(ax,fisp,psif,labels,orange,blue,ink)
hold(ax,'on')
y = 1:numel(fisp);
plot(ax,[fisp psif].',[y;y],'-','Color',[0.64 0.73 0.78],'LineWidth',1.3)
h1 = plot(ax,fisp,y,'o','MarkerSize',7,'MarkerFaceColor',orange,'MarkerEdgeColor','w');
h2 = plot(ax,psif,y,'o','MarkerSize',7,'MarkerFaceColor',blue,'MarkerEdgeColor','w');
set(ax,'YDir','reverse','YLim',[0.45 numel(y)+0.55], ...
    'YTick',y,'YTickLabel',labels,'XGrid','on')
format_axes(ax,ink)
lgd = legend(ax,[h1 h2],{'FISP','PSIF'},'Orientation','horizontal', ...
    'Box','off','FontSize',10,'TextColor',ink);
pos = ax.Position;
lgd.Units = 'normalized';
lgd.Position(1:2) = [pos(1)+pos(3)-lgd.Position(3), pos(2)+pos(4)+0.007];
end

function format_axes(ax,ink)
set(ax,'Color','w','Box','off','TickDir','out','FontSize',10.5, ...
    'XColor',ink,'YColor',ink,'GridColor',ink,'GridAlpha',0.15)
end

function heading(fig,y,str,ink)
annotation(fig,'textbox',[0.052 y 0.93 0.053],'String',str, ...
    'EdgeColor','none','Margin',0,'FontSize',12.5,'FontWeight','bold','Color',ink)
end

function save_figure(fig,folder,name)
drawnow
% Use the same canvas and margins for the vector and raster exports.
fig.PaperUnits = 'inches';
fig.PaperSize = fig.Position(3:4);
fig.PaperPosition = [0 0 fig.PaperSize];
print(fig,fullfile(folder,[name '.pdf']),'-dpdf','-vector')
print(fig,fullfile(folder,[name '.png']),'-dpng','-r300')
close(fig)
end
