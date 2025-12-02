clear all
close all
clc
format long
beep off

%% Load wetland dataset
wetland_file='wetland_data_T6_30_09_25.mat'; 
load(wetland_file);   

%% Compute instantaneous fluxes
flux_model=gradient(Ysol(:,2),Tsol); % net flux
flux_prod=gradient(Ysol(:,3),Tsol); % CH4 produced
flux_ox=gradient(Ysol(:,4),Tsol); % CH4 oxidised

set(gcf,'Units','normalized','Position',[0 0 1 1]);
t=tiledlayout(3,2,'Padding','compact','TileSpacing','compact');

%% COLUMN 1: Methane dynamics

%% methane flux
nexttile(1)
hold on

t_years_model=2009+Tsol/365; 
t_years_data=2009+DT_cumulative_overall/365;

plot(t_years_model, flux_model, '-', 'Color', [0 0.4470 0.7410], 'LineWidth', 2); % model
scatter(t_years_data, oFCH4_overall, 50, [0.6350 0.0780 0.1840], 'x', 'LineWidth', 2); % data
box on
hold off
set(gca,'FontSize',24)
legend('Model','Data','Interpreter','latex','FontSize',20)

xlabel('Year','Interpreter','latex','FontSize',30)
ylabel('$f_e$ (mg cm$^{-2}$ d$^{-1})$','Interpreter','latex','FontSize',30)

xlim([2009 2017])
xticks(2009:2017)

%% cumulative emissions 
nexttile(3)
hold on

t_years_model=2009+Tsol/365; 
t_years_data=2009+DT_cumulative_pinned_overall/365;

% Plot model and data
plot(t_years_model,Ysol(:,2),'-','Color',[0 0.4470 0.7410],'LineWidth',2); % modelled
plot(t_years_data,TCH4_overall,'-', 'Color', [0.6350 0.0780 0.1840],'LineWidth',2); % observed
box on
hold off
set(gca,'FontSize',24)
legend('Model','Data','Interpreter','latex','FontSize',20,'Location','southeast')

xlabel('Year','Interpreter','latex','FontSize',30)
ylabel('$M_e$ (mg cm$^{-2}$)','Interpreter','latex','FontSize',30)
xlim([2009 2017])
xticks(2009:2017)

%% relative contributions
nexttile(5)
hold on

t_years=2009+Tsol/365;

plot(t_years,flux_prod,'--','Color',[0.4660 0.6740 0.1880],'LineWidth',2); % produced
plot(t_years,flux_ox, '--','Color',[0.8500 0.3250 0.0980],'LineWidth',2); % oxidised
plot(t_years,flux_model,'-','Color',[0 0.4470 0.7410],'LineWidth',2); % emitted
hold off
set(gca,'FontSize',24)
legend('Produced','Oxidised','Emitted','Interpreter','latex','FontSize',20)
box on
xlabel('Year','Interpreter','latex','FontSize',30)
ylabel('$f_{p},f_{o},f_{e}$ (mg cm$^{-2}$ d$^{-1}$)','Interpreter','latex','FontSize',30)
xlim([2009 2017])
xticks(2009:2017)

%% environmental drivers

%% water table depth
t_plot=[]; 
WTD_plot=[];
for i = 1:length(DT_cumulative_overall)-1
    t_plot(end+1)=2009+DT_cumulative_overall(i)/365;
    WTD_plot(end+1)=WTD_overall(i);
    if mod(DT_cumulative_overall(i),365)>mod(DT_cumulative_overall(i+1),365)
        t_plot(end+1) = NaN;
        WTD_plot(end+1) = NaN;
    end
end
t_plot(end+1)=2009+DT_cumulative_overall(end)/365;
WTD_plot(end+1)=WTD_overall(end);

nexttile(2)
plot(t_plot,WTD_plot,'-','Color',[0.7 0.4 0.8],'LineWidth',2)
hold on
scatter(2009 + DT_cumulative_overall/365, WTD_overall,'kx','LineWidth',2)
set(gca,'FontSize',24)
xlabel('Year','Interpreter','latex','Fontsize',30)
ylabel('$z_w$ (cm)','Interpreter','latex','Fontsize',30)
xlim([2009 2017])
xticks(2009:2017)
grid off

%% soil temperature
t_plot=[];
STemp_plot=[];
for i=1:length(DT_cumulative_overall)-1
    t_plot(end+1)=2009+DT_cumulative_overall(i)/365;
    STemp_plot(end+1)=STemp_overall(i);
    if mod(DT_cumulative_overall(i),365)>mod(DT_cumulative_overall(i+1),365)
        t_plot(end+1)=NaN;
        STemp_plot(end+1) = NaN;
    end
end
t_plot(end+1) = 2009+DT_cumulative_overall(end)/365;
STemp_plot(end+1)=STemp_overall(end);

nexttile(4)
plot(t_plot,STemp_plot,'-x','Color',[0.7 0.6 0.1],'LineWidth',2)
hold on
scatter(2009+DT_cumulative_overall/365, STemp_overall,'kx','LineWidth',2)
set(gca,'FontSize',24)
xlabel('Year','Interpreter','latex','FontSize',30)
ylabel('$T$ ($^\circ$C)','Interpreter','latex','FontSize',30)
xlim([2009 2017])
xticks(2009:2017)
grid off

%% NDVI
t_shifted=interpolated_DT_overall-tau_NDVI;
t_shifted_clamped = min(max(t_shifted, interpolated_DT_overall(1)),interpolated_DT_overall(end));
NDVI_shifted_interp = interp1(interpolated_DT_overall, interpolated_NDVI_overall, t_shifted_clamped,'linear');

t_plot=[]; 
NDVI_plot=[];
for i=1:length(DT_cumulative_overall)-1
    t_plot(end+1)=2009 + DT_cumulative_overall(i)/365;
    NDVI_plot(end+1)=NDVI_overall(i);
    if mod(DT_cumulative_overall(i),365) > mod(DT_cumulative_overall(i+1),365)
        t_plot(end+1)=NaN;
        NDVI_plot(end+1)=NaN;
    end
end
t_plot(end+1)=2009+DT_cumulative_overall(end)/365;
NDVI_plot(end+1)=NDVI_overall(end);

% For shifted NDVI
t_interpolated_plot=[]; NDVI_shift_plot=[];
for i=1:length(t_shifted_clamped)-1
    t_interpolated_plot(end+1) = 2009 + interpolated_DT_overall(i)/365;
    NDVI_shift_plot(end+1) = NDVI_shifted_interp(i);
    if mod(interpolated_DT_overall(i),365)>mod(interpolated_DT_overall(i+1),365)
        t_interpolated_plot(end+1) = NaN;
        NDVI_shift_plot(end+1) = NaN;
    end
end
t_interpolated_plot(end+1) = 2009 + interpolated_DT_overall(end)/365;
NDVI_shift_plot(end+1) = NDVI_shifted_interp(end);

nexttile(6)
pp1 = plot(t_plot,NDVI_plot,'Color',[0.4 0.7 0.3],'LineWidth',2);
hold on
scatter(2009 + DT_cumulative_overall/365, NDVI_overall,'kx','LineWidth',2)
pp2 = plot(t_interpolated_plot, NDVI_shift_plot,'--','Color',[0 0 1 0.4],'LineWidth',2);
set(gca,'FontSize',24)
legend([pp1 pp2],'Observed','Shifted','Interpreter','latex','FontSize',20,'Location','southeast')
xlabel('Year','Interpreter','latex','FontSize',30)
ylabel('NDVI','Interpreter','latex','FontSize',30)
xlim([2009 2017])
xticks(2009:2017)
grid off





