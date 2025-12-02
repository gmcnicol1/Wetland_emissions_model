clc;
clear;
close all;

syms zw T NDVI D Qo Qp kp ko kEP zb zs p1 p2 p3 real

fT_p=Qp^((T-30)/10);
fT_o=Qo^((T-30)/10);
fb_p=((1+NDVI)/2)^p3;
fw_o=exp(-p2*(zw-zb));
kD=D/(zw-zb)^2;
ke=kD+kEP;
fw_p_low=((zw-zb)/(zs-zb)); % zw<zs
fw_p_high=((zs-zb)/(zw-zb))^p1; % zw >= z

% steady state methane
Ms_low=kp*fb_p*fT_p*fw_p_low/(ko*fT_o*fw_o+ke);
Ms_high=kp*fb_p*fT_p*fw_p_high/(ko*fT_o*fw_o+ke);

dMs_low=diff(Ms_low,zw);
dMs_high=diff(Ms_high,zw);

param_to_vary='T';

sweep_vals=[0:1:30];

rep_vals=[5,15,25]; % representative values to plot

all_param_names={'kp','p1','ko','p2','Qp','Qo','zb','D','p3','kEP','zs','T','NDVI'};
base_vals=[1, 1, 200, 0.1, 5, 1.5, -100, 1.3, 1, 0.01, 0, 20, 0.8];

syms zw T NDVI D Qo Qp kp ko kEP zb zs p1 p2 p3 real
sym_params=[kp, p1, ko, p2, Qp, Qo, zb, D, p3, kEP, zs, T, NDVI];

param_idx = find(strcmp(param_to_vary,all_param_names));
if isempty(param_idx)
    error('Invalid parameter name: %s', param_to_vary);
end
param_sym_to_vary=sym_params(param_idx);

peak_emissions=zeros(size(sweep_vals));
peak_depths=zeros(size(sweep_vals));
zw_vals=linspace(-25,200,1000);

figure;
set(gcf,'Position',[100, 100, 1200, 450]);
t=tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

ax1=nexttile(1);
hold(ax1,'on')
title(ax1,'(a)','Interpreter','Latex', 'FontSize', 24);

ax2=nexttile(2);
hold(ax2,'on')
title(ax2,'(b)','Interpreter','Latex', 'FontSize', 24);

plot_handles=gobjects(length(rep_vals),1);

for idx=1:length(sweep_vals)
    curr_vals=base_vals;
    curr_vals(param_idx)=sweep_vals(idx);
    curr_vals=curr_vals(:).';

    % Substitute parameters into symbolic expressions
    Ms_low_num=subs(Ms_low,sym_params,curr_vals);
    Ms_high_num=subs(Ms_high,sym_params,curr_vals);
    dMs_low_num=subs(dMs_low,sym_params,curr_vals);
    dMs_high_num=subs(dMs_high,sym_params,curr_vals);
    ke_num=subs(ke,sym_params,curr_vals);

    Ms_low_fn=matlabFunction(Ms_low_num,'Vars',zw);
    Ms_high_fn=matlabFunction(Ms_high_num,'Vars',zw);
    dMs_low_fn=matlabFunction(dMs_low_num,'Vars',zw);
    dMs_high_fn=matlabFunction(dMs_high_num,'Vars',zw);
    ke_fn=matlabFunction(ke_num,'Vars',zw);

    % Evaluate over zw_vals
    dMs_vals=zeros(size(zw_vals));
    fe_vals=zeros(size(zw_vals));
    for i=1:length(zw_vals)
        z=zw_vals(i);
        if z < 0
            dMs_vals(i)=dMs_low_fn(z);
            fe_vals(i)=ke_fn(z)*Ms_low_fn(z);
        else
            dMs_vals(i)=dMs_high_fn(z);
            fe_vals(i)=ke_fn(z)*Ms_high_fn(z);
        end
    end

    if any(abs(rep_vals-curr_vals(param_idx))<1e-10)
        ph=plot(ax1,zw_vals,fe_vals,'LineWidth',2,'DisplayName',sprintf('%s=%.3f',param_to_vary,curr_vals(param_idx)));

        [~,rep_idx]=min(abs(rep_vals-curr_vals(param_idx)));
        plot_handles(rep_idx)=ph;
    end

    [peak_emissions(idx),i_peak]=max(fe_vals);
    peak_depths(idx)=zw_vals(i_peak);
end

set(ax1,'FontSize',28);
xlim(ax1,[-25 200]);
xlabel(ax1,'$z_{w}$ (cm)','Interpreter','latex','FontSize',36);
ylabel(ax1,'$f_{e}^{*}$ (mg cm$^{-2}$ d$^{-1}$)','Interpreter','latex','FontSize',36);
grid(ax1, 'off');
box(ax1,'on')
legend(ax1, plot_handles,{'$T$=5$^{\circ}$C','$T$=15$^{\circ}$C','$T$=25$^{\circ}$C'},'Interpreter', 'latex', 'Location', 'northeast', 'NumColumns', 1, 'FontSize', 28);

set(ax2, 'FontSize', 24);
plot(ax2, sweep_vals, peak_depths, 'k-', 'LineWidth', 2);
xlabel(ax2,'$T$ ($^{\circ}$C)', 'Interpreter', 'latex', 'FontSize', 30);
ylabel(ax2, '$z_{p}$ (cm)', 'Interpreter', 'latex', 'FontSize', 30);
grid(ax2, 'off');
box(ax2,'on')

pos_main=ax2.Position;
inset_width=0.35*pos_main(3);
inset_height=0.35*pos_main(4);
inset_x=pos_main(1)+0.6*pos_main(3);
inset_y=pos_main(2)+0.1*pos_main(4);

ax_inset = axes('Position', [inset_x inset_y inset_width inset_height]);
plot(ax_inset, sweep_vals, peak_emissions, 'k-', 'LineWidth', 2);
set(ax_inset, 'FontSize', 20);
ylabel(ax_inset, 'max($f_{e}^{*}$)', 'Interpreter', 'latex', 'FontSize', 24);
grid(ax_inset, 'off');
box(ax_inset,'on')
xlim(ax_inset, [min(sweep_vals), max(sweep_vals)]);

title(ax1,'(a)','Interpreter','Latex','FontSize',36);
title(ax2,'(b)','Interpreter','Latex','FontSize',36);

