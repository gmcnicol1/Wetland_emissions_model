clear all
close all
format long
clc
beep off

figure;
set(gcf,'Position', [100, 100, 1400, 900]);
t=tiledlayout(2,2,'TileSpacing','Compact','Padding','Compact');

load('Morris_strength_emissions_depth_25cm.mat')

colors=colorcube(10);
colors(10,:)=[0.1 0.5 0.1];

nexttile(1);
hold on;
for i=1:num_params
    scatter(muabs(i),sigma(i),400,'filled','MarkerFaceColor',colors(i,:),'MarkerEdgeColor','k');
end
set(gca,'FontSize',30);
xlabel('$\mu^{*}$', 'Interpreter', 'Latex', 'FontSize',48);
ylabel('$\sigma$', 'Interpreter', 'Latex', 'FontSize',48);
title('(a)', 'Interpreter', 'Latex', 'FontSize',48);
grid off
legend('$k_{p}$','$p_{1}$','$k_{o}$','$p_{2}$','$Q_{10}^{(p)}$','$Q_{10}^{(o)}$','$z_{b}$','$p_{3}$','$k_{EP}$','$\tau$','Interpreter','Latex','FontSize',30,'Location','Southeast','NumColumns',2);
box on

nexttile(2);
hold on;
for i=1:num_params
    plot(i,MI(i),'o','MarkerSize',25,'MarkerFaceColor',colors(i,:),'MarkerEdgeColor','k');
end
set(gca,'FontSize',30);
xtick_labels={'$k_{p}$','$p_{1}$','$k_{o}$','$p_{2}$','$Q_{10}^{(p)}$','$Q_{10}^{(o)}$','$z_{b}$','$p_{3}$','$k_{EP}$','$\tau$'};  
set(gca,'XTick',1:num_params,'XTickLabel',xtick_labels,'TickLabelInterpreter','latex','FontSize',30);  
grid off
xlabel('Parameter','Interpreter','Latex','FontSize',48);
ylabel('$M$','Interpreter','Latex','FontSize',48);
title('(b)', 'Interpreter', 'Latex', 'FontSize',48);
box on

nexttile(3);
hold on;
for i=1:num_params
    scatter(muabsrel(i),sigmarel(i),400,'filled','MarkerFaceColor',colors(i,:),'MarkerEdgeColor','k');
end
set(gca,'FontSize',30);
xlabel('$\mu^{*}_{r}$', 'Interpreter', 'Latex', 'FontSize',48);
ylabel('$\sigma_{r}$', 'Interpreter', 'Latex', 'FontSize',48);
title('(c)', 'Interpreter', 'Latex', 'FontSize',48);
grid off
legend('$k_{p}$','$p_{1}$','$k_{o}$','$p_{2}$','$Q_{10}^{(p)}$','$Q_{10}^{(o)}$','$z_{b}$','$p_{3}$','$k_{EP}$','$\tau$','Interpreter','Latex','FontSize',30,'Location','Southeast','NumColumns',2);
box on

nexttile(4);
hold on;
for i=1:num_params
    plot(i,MIrel(i),'o','MarkerSize',25,'MarkerFaceColor',colors(i,:),'MarkerEdgeColor','k');
end
set(gca,'FontSize',30);
xtick_labels={'$k_{p}$','$p_{1}$','$k_{o}$','$p_{2}$','$Q_{10}^{(p)}$','$Q_{10}^{(o)}$','$z_{b}$','$p_{3}$','$k_{EP}$','$\tau$'};  
set(gca,'XTick',1:num_params,'XTickLabel',xtick_labels,'TickLabelInterpreter','latex','FontSize',30);  
grid off
xlabel('Parameter','Interpreter','Latex','FontSize',48);
ylabel('$M_{r}$','Interpreter','Latex','FontSize',48);
title('(d)', 'Interpreter', 'Latex', 'FontSize',48);
box on

%% Plotting MI vs. water table depth
figure(2)
set(gcf,'Position', [100, 100, 1400, 900]);
t=tiledlayout(2,1,'TileSpacing','Compact','Padding','Compact');

load('Morris_strength_variable_depth_emissions.mat');

ax1=nexttile(1);
hold(ax1,'on');
for i=1:num_params
    plot(ax1, z_range, MI_vs_z(:,i), '-o', 'LineWidth', 2.5, ...
        'Color', colors(i,:), 'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor','k');
end
xlim(ax1, [-25 200]);
set(ax1,'FontSize',30);
legend(ax1, xtick_labels, 'Interpreter','latex', 'FontSize', 30, 'Location', 'eastoutside');
xlabel(ax1,'$z_{w}$ (cm)', 'Interpreter','latex', 'FontSize', 48);
ylabel(ax1,'$M$', 'Interpreter','latex', 'FontSize', 48);
title(ax1,'(a)','Interpreter','latex', 'FontSize', 48);
grid(ax1,'off');
box on

ax2=nexttile(2);
hold(ax2,'on');
for i=1:num_params
    plot(ax2, z_range, MIrel_vs_z(:,i), '-o', 'LineWidth', 2.5, ...
        'Color', colors(i,:), 'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor','k');
end
xlim(ax2, [-25 200]);
set(ax2,'FontSize',30);
xlabel(ax2,'$z_{w}$ (cm)', 'Interpreter','latex', 'FontSize', 48);
ylabel(ax2,'$M_{r}$', 'Interpreter','latex', 'FontSize', 48);
title(ax2,'(b)','Interpreter','latex', 'FontSize', 48);
grid(ax2,'off');
box on

drawnow;
pause(0.05);

%% Inset relative placement 
inset_relpos = [0.58 0.55 0.35 0.33]; 

% Compute absolute inset position for ax1
p1 = ax1.Position;
inset_pos1=[p1(1) + inset_relpos(1)*p1(3),p1(2) + inset_relpos(2)*p1(4),inset_relpos(3)*p1(3),inset_relpos(4)*p1(4) ];

ax_inset1=axes('Units','normalized','Position',inset_pos1,'Box','on','Parent',gcf);
hold(ax_inset1,'on');
for i = 1:num_params
    plot(ax_inset1, z_range, MI_vs_z(:,i), '-o', 'LineWidth', 2.5,'Color', colors(i,:), 'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor','k', 'MarkerSize',5);
end
xlim(ax_inset1, [min(z_range) max(z_range)]);
ylim(ax_inset1, [0 0.15]);
set(ax_inset1,'FontSize',18,'TickLabelInterpreter','latex');

% Compute absolute inset position for ax2
p2=ax2.Position;
inset_pos2=[p2(1)+inset_relpos(1)*p2(3),p2(2)+inset_relpos(2)*p2(4),inset_relpos(3)*p2(3),inset_relpos(4)*p2(4)];

ax_inset2=axes('Units','normalized','Position',inset_pos2,'Box','on','Parent',gcf);
hold(ax_inset2,'on');
for i = 1:num_params
    plot(ax_inset2, z_range, MIrel_vs_z(:,i), '-o', 'LineWidth', 2.5,'Color', colors(i,:), 'MarkerFaceColor', colors(i,:), 'MarkerEdgeColor','k', 'MarkerSize',5);
end
xlim(ax_inset2, [min(z_range) max(z_range)]);
ylim(ax_inset2, [0 0.5]);
set(ax_inset2,'FontSize',18,'TickLabelInterpreter','latex');
