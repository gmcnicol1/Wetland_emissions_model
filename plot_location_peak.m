clc;
clear;
close all;

syms zw T NDVI D Qo Qp kp ko kEP zb zs p1 p2 p3 real
all_param_names={'kp','p1','ko','p2','Qp','Qo','zb','D','p3','kEP','zs','T','NDVI'};
base_vals=[1, 1, 200, 0.1, 5, 1.5, -100, 1.3, 1, 0.001, 0, 20, 0.8];
sym_params=[kp, p1, ko, p2, Qp, Qo, zb, D, p3, kEP, zs, T, NDVI];
zw_vals=linspace(-25,200,1000);

fT_p=Qp^((T-30)/10);
fT_o=Qo^((T-30)/10);
fb_p=((1+NDVI)/2)^p3;
fw_o=exp(-p2*(zw-zb));
kD=D/(zw-zb)^2;
ke=kD+kEP;
fw_p_low=((zw-zb)/(zs-zb));
fw_p_high=((zs-zb)/(zw-zb))^p1;
Ms_low=kp*fb_p*fT_p*fw_p_low./(ko*fT_o*fw_o+ke);
Ms_high=kp*fb_p*fT_p*fw_p_high./(ko*fT_o*fw_o+ke);

figure(1)
set(gcf,'Units', 'normalized', 'Position', [0 0 1 1]);
t=tiledlayout(3,2,'Padding','compact','TileSpacing','compact');

%% p2
param_idx=find(strcmp(all_param_names,'p2'));
param_name='p_2'; 
param_units='cm^{-1}'; 
param_axis='cm^{-1}';
sweep_vals=[1e-2:0.5e-2:0.1, 0.105:0.5e-2:0.25];
rep_vals=[1e-2, 5e-2, 7.5e-2, 1e-1, 1.25e-1, 1.5e-1, 2e-1];
[ax_a,ax_b]=compute_and_plot_panels(zw_vals, base_vals, sym_params, Ms_low, Ms_high, ke, param_idx, sweep_vals, rep_vals, param_name, param_units, param_axis,...
    nexttile(t,1), nexttile(t,2), '(a)', '(b)');

%% kEP
param_idx=find(strcmp(all_param_names,'kEP'));
param_name='k_{EP}';   param_units='d^{-1}';   param_axis='d^{-1}';
sweep_vals=unique([logspace(log10(1e-3), log10(1e-1), 50), [1e-3, 5e-3, 1e-2, 5e-2, 1e-1]]);
rep_vals=[1e-3, 5e-3, 1e-2, 5e-2, 1e-1];
[ax_c, ax_d]=compute_and_plot_panels(zw_vals, base_vals, sym_params, Ms_low, Ms_high, ke, param_idx, sweep_vals, rep_vals, param_name, param_units, param_axis,...
    nexttile(t,3), nexttile(t,4), '(c)', '(d)');

%% p1
param_idx=find(strcmp(all_param_names,'p1'));
param_name='p_{1}';   param_units='';   param_axis='';
sweep_vals=unique([0:0.05:1,1.25:0.25:5, 0, 1, 2, 3, 4, 5]);
rep_vals=[0, 1, 2, 3, 4, 5];
[ax_e, ax_f]=compute_and_plot_panels(zw_vals, base_vals, sym_params, Ms_low, Ms_high, ke, param_idx, sweep_vals, rep_vals, param_name, param_units, param_axis,...
    nexttile(t,5), nexttile(t,6), '(e)', '(f)');

function [ax1, ax2] = compute_and_plot_panels(zw_vals,base_vals,sym_params,Ms_low,Ms_high,ke,param_idx,sweep_vals,rep_vals,param_name,param_units,param_axis,ax1,ax2,label1,label2)

    hold(ax1,'on'); 
    hold(ax2,'on');
    peak_emissions=zeros(size(sweep_vals));
    peak_depths=zeros(size(sweep_vals));
    sa_peaks=zeros(size(sweep_vals));

    for i=1:length(sweep_vals)
        curr_vals=base_vals;
        curr_vals(param_idx)=sweep_vals(i);

        Ms_low_fn=matlabFunction(subs(Ms_low, sym_params, curr_vals), 'Vars', sym('zw'));
        Ms_high_fn=matlabFunction(subs(Ms_high, sym_params, curr_vals), 'Vars', sym('zw'));
        ke_fn=matlabFunction(subs(ke, sym_params, curr_vals), 'Vars', sym('zw'));

        fe_vals=zeros(size(zw_vals));
        for j=1:length(zw_vals)
            z=zw_vals(j);
            if z<0
                fe_vals(j)=ke_fn(z)*Ms_low_fn(z);
            else
                fe_vals(j)=ke_fn(z)*Ms_high_fn(z);
            end
        end

        % Left plot
        if any(abs(rep_vals - curr_vals(param_idx))<1e-10)
            plot(ax1,zw_vals,fe_vals,'LineWidth',2);
            box on
        end

        % Numerical max
        [peak_emissions(i), i_peak]=max(fe_vals);
        peak_depths(i)=zw_vals(i_peak);

        % Semi-analytical
        sa_peaks(i)=compute_semi_analytical(curr_vals);
    end

    grid(ax1,'off');
    set(ax1,'FontSize',24);
    box(ax1,'on');

    panel_letter=label1;
    text(ax1,0.06,0.95,panel_letter,'Units','normalized','Interpreter','latex','FontSize',30,'FontWeight','bold','HorizontalAlignment','right','VerticalAlignment','top');

    xlabel(ax1,'$z_w$ (cm)','Interpreter','latex','FontSize',32);
    ylabel(ax1,'$f_e^*$ (mg cm$^{-2}$ d$^{-1})$','Interpreter','latex','FontSize',32);
    xlim(ax1, [-25 200]);
    box on

    plot(ax2,sweep_vals,peak_depths,'k-','LineWidth',2,'DisplayName','Full model');
    box on
    hold(ax2,'on');
    plot(ax2,sweep_vals,sa_peaks,'rx','MarkerSize',12,'LineWidth',2,'DisplayName','Reduced model');
    grid(ax2,'off'); 
    set(ax2,'FontSize',24);
    panel_letter=label2; 
    text(ax2,0.06,0.95,panel_letter,'Units','normalized','Interpreter','latex','FontSize', 30,'FontWeight','bold','HorizontalAlignment','right','VerticalAlignment','top');

    legend(ax2,'Interpreter','latex','Location','best'); 

    if strcmp(label2,'(b)')
        xlabel(ax2,'$p_{2}$  (cm$^{-1}$)','Interpreter','latex','FontSize',32);
    elseif strcmp(label2,'(d)')
        xlabel(ax2,'$k_{EP}$  (d$^{-1}$)','Interpreter','latex','FontSize',32);
    elseif strcmp(label2,'(f)')
        xlabel(ax2,'$p_{1}$','Interpreter','latex','FontSize',32);
    else
        if isempty(param_axis)
            xlabel(ax2,sprintf('$%s$', param_name),'Interpreter','latex','FontSize',32);
        else
            xlabel(ax2,sprintf('$%s$  %s', param_name, param_axis),'Interpreter','latex','FontSize',32);
        end
    end

    ylabel(ax2,'$z_p$ (cm)','Interpreter','latex','FontSize',32);
    legend(ax2,'Interpreter','latex','Location','best');

    if param_idx==find(strcmp('p2',{'kp','p1','ko','p2','Qp','Qo','zb','D','p3','kEP','zs','T','NDVI'}))
        legend(ax1, ...
            '$p_{2}=1.0\times10^{-2}$ cm$^{-1}$', ...
            '$p_{2}=5.0\times10^{-2}$ cm$^{-1}$', ...
            '$p_{2}=7.5\times10^{-2}$ cm$^{-1}$', ...
            '$p_{2}=1.0\times10^{-1}$ cm$^{-1}$', ...
            '$p_{2}=1.25\times10^{-1}$ cm$^{-1}$', ...
            '$p_{2}=1.5\times10^{-1}$ cm$^{-1}$', ...
            '$p_{2}=2.0\times10^{-1}$ cm$^{-1}$', ...
            'Interpreter','latex','Location','northeast','FontSize',18,'NumColumns',2);
    elseif param_idx==find(strcmp('kEP',{'kp','p1','ko','p2','Qp','Qo','zb','D','p3','kEP','zs','T','NDVI'}))
        legend(ax1, ...
            '$k_{EP}=1.0\times10^{-3}$ d$^{-1}$', ...
            '$k_{EP}=5.0\times10^{-3}$ d$^{-1}$', ...
            '$k_{EP}=1.0\times10^{-2}$ d$^{-1}$', ...
            '$k_{EP}=5.0\times10^{-2}$ d$^{-1}$', ...
            '$k_{EP}=1.0\times10^{-1}$ d$^{-1}$', ...
            'Interpreter','latex','Location','northeast','FontSize',18,'NumColumns',2);
    elseif param_idx==find(strcmp('p1',{'kp','p1','ko','p2','Qp','Qo','zb','D','p3','kEP','zs','T','NDVI'}))
        legend(ax1, ...
            '$p_{1}=0$', ...
            '$p_{1}=1$', ...
            '$p_{1}=2$', ...
            '$p_{1}=3$', ...
            '$p_{1}=4$', ...
            '$p_{1}=5$', ...
            'Interpreter','latex','Location','northeast','FontSize',18,'NumColumns',2);
    end

    % inset
    pos=ax2.Position;
    inset_ax=axes('Position',[pos(1)+0.5*pos(3), pos(2)+0.55*pos(4), 0.35*pos(3),0.35*pos(4)]);
    plot(inset_ax, sweep_vals, peak_emissions,'k-','LineWidth',2);
    box on
    set(inset_ax,'FontSize',20);
    ylabel(inset_ax,'max($f_e^*$)','Interpreter','latex','FontSize',24);
    grid(inset_ax,'off');
end

function zw_peak=compute_semi_analytical(vals)
kp=vals(1);
p1=vals(2);
ko=vals(3);
p2=vals(4);
Qp=vals(5);
Qo=vals(6);
zb=vals(7);
D=vals(8);
p3=vals(9);
kEP=vals(10);
zs=vals(11);
T=vals(12);
NDVI=vals(13);

kD_fun=@(zw) D./(zw-zb).^2 + kEP;
fT_o=Qo^((T-30)/10);

% f = @(zw) ko*fT_o*(kD_fun(zw).*(p2-p1./(zw-zb))-2*D./(zw-zb).^3).*exp(-p2*(zw-zb))-kEP./(zw-zb).*(p1*kD_fun(zw)+2*D./(zw-zb).^2)+D./(zw-zb).^3.*((2-p1)*kD_fun(zw)-2*D./(zw-zb).^2);
f = @(zw) ko.*fT_o.*(p2-p1./(zw-zb)).*exp(-p2.*(zw-zb))-(p1.*kEP)./(zw-zb)+((2-p1).* D)./(zw-zb).^3;

lower=max([zb+0.01, 0.01]);
upper=200;
try
    zw_peak=fzero(f,[lower, upper]);
catch
    zw_peak=NaN;
end
if ~isnan(zw_peak) && zw_peak>200
    zw_peak = 200;
end
end


