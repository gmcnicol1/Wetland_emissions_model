clc
clear all
close all
format long
beep off

%% data extraction and remove outliers

data=readtable('Chamber_GAM_model_data.csv'); % Load the CSV file and filter data

wetland_filter=strcmp(data.Wetland_Chamber,'P1_1'); % choose wetland

filtered_data=data(wetland_filter,:);
filtered_data.methane_flux_log_mg_m2_hr=24/10000*exp(filtered_data.methane_flux_log_mg_m2_hr); % convert flux to mg/cm^2/d

% remove outliers

% Compute IQR
Q1=quantile(filtered_data.methane_flux_log_mg_m2_hr,0.25);
Q3=quantile(filtered_data.methane_flux_log_mg_m2_hr,0.75);
IQR=Q3-Q1;

% Define outlier bounds
lower_bound=0;
upper_bound=Q3+20*IQR;

outlier_mask=filtered_data.methane_flux_log_mg_m2_hr>=lower_bound & filtered_data.methane_flux_log_mg_m2_hr<=upper_bound;
filtered_data=filtered_data(outlier_mask,:);

% interpret dates
date_parsed=datetime(string(filtered_data.Date),'InputFormat','MM/dd/yyyy');

[unique_dates,first_indices]=unique(date_parsed,'stable');
filtered_data=filtered_data(first_indices,:);
valid_datetime=unique_dates;

%% corrections to data
H=50;
WFPS_frac=filtered_data.WFPS_pcnt_fld/100; % WFPS as fraction

zw_est=H.*(WFPS_frac-1); % estimate water depth

zero_idx=filtered_data.Water_depth_cm_fld==0; % replace water depth

filtered_data.Water_depth_cm_fld(zero_idx)=max(zw_est(zero_idx),-49.9);

% convert NDVI>1 to NDVI=1
one_idx=filtered_data.NDVI_rs>1;
filtered_data.NDVI_rs(one_idx)=1;

%% simulation properties

simulation_start_date=datetime('01-Jan-2009','InputFormat','dd-MMM-yyyy'); % start date 
simulation_end_date=datetime('31-Dec-2016','InputFormat','dd-MMM-yyyy'); % end date
simulation_start_year=year(simulation_start_date);
simulation_end_year=year(simulation_end_date);

simulation_total_years=simulation_end_year-simulation_start_year+1;

data_by_year=cell(1,simulation_total_years);

% Initialize results
F_time=[];
Emission_rate=[];
WTD_overall=[];
oFCH4_overall=[];
STemp_overall=[];
DT_overall=[];
interpolated_DT_overall=[];
interpolated_STemp_overall=[];
interpolated_WTD_overall=[];
interpolated_Delta_T_overall=[];
interpolated_DT_overall_pinned=[];
interpolated_STemp_overall_pinned=[];
interpolated_WTD_overall_pinned=[];
WTD_overall_pinned=[];
oFCH4_overall_pinned=[];
STemp_overall_pinned=[];
Delta_T_overall=[];
T_overall=[];
Y_overall=[];
Emission_rate_final=[];
DT_cumulative_overall=[];
TCH4_overall=[];
DT_cumulative_pinned_overall=[];
NDVI_overall=[];
NDVI_overall_pinned=[];
interpolated_NDVI_overall=[];
interpolated_NDVI_overall_pinned=[];

%% extract data for each year and concatenate

for year=simulation_start_year:simulation_end_year

    start_date=datetime(['01-Jan-' num2str(year)],'InputFormat','dd-MMM-yyyy'); 
    end_date=datetime(['31-Dec-' num2str(year)],'InputFormat','dd-MMM-yyyy');

    % filter dates within current year
    year_indices=find((valid_datetime>=start_date) & (valid_datetime<=end_date));

    % filter dates within current year
    year_indices=find((valid_datetime>=start_date) & (valid_datetime<=end_date));

    if isempty(year_indices)
        continue; % skip year if no data for year
    end

    filtered_dates_year=valid_datetime(year_indices);
    filtered_data_year=filtered_data(year_indices,:);

    % time steps
    Delta_T=days(diff(filtered_dates_year));
    Delta_T_year_pinned=[floor(mean(Delta_T));Delta_T;mean(Delta_T);floor(mean(Delta_T))]; % including pinning end points

    DT_year=days(filtered_dates_year-start_date); % days since start of year
    DT_cumulative=days(filtered_dates_year-simulation_start_date); % days since start of simulation
    DT_year_pinned=[DT_year(1)-floor(mean(Delta_T));DT_year;DT_year(end)+floor(mean(Delta_T))];
    DT_cumulative_pinned=[DT_cumulative(1)-floor(mean(Delta_T));DT_cumulative;DT_cumulative(end)+floor(mean(Delta_T))];
    
    DT_cumulative_overall=[DT_cumulative_overall;DT_cumulative];
    DT_cumulative_pinned_overall=[DT_cumulative_pinned_overall;DT_cumulative_pinned];

    data_by_year{year-simulation_start_year+1}=struct('dates',filtered_dates_year,'data',filtered_data_year,'DT',DT_year);

    % data 

    WTD_year=data_by_year{year-simulation_start_year+1}.data.Water_depth_cm_fld; % water table depth
    oFCH4_year=data_by_year{year-simulation_start_year+1}.data.methane_flux_log_mg_m2_hr; % observed CH4 flux
    STemp_year=data_by_year{year-simulation_start_year+1}.data.SoilT_C_fld; % soil temperature
    NDVI_year=data_by_year{year-simulation_start_year+1}.data.NDVI_rs; % NDVI

    WTD_overall=[WTD_overall;WTD_year];
    oFCH4_overall=[oFCH4_overall;oFCH4_year];
    STemp_overall=[STemp_overall;STemp_year];
    NDVI_overall=[NDVI_overall;NDVI_year];

    % pin solutions at start and end of growing season

    WTD_year_pinned=[WTD_year(1);data_by_year{year-simulation_start_year+1}.data.Water_depth_cm_fld;WTD_year(end)];
    oFCH4_year_pinned=[0;data_by_year{year-simulation_start_year+1}.data.methane_flux_log_mg_m2_hr;0];
    STemp_year_pinned=[0;data_by_year{year-simulation_start_year+1}.data.SoilT_C_fld;0];
    NDVI_year_pinned=[NDVI_year(1);data_by_year{year-simulation_start_year+1}.data.NDVI_rs;NDVI_year(end)];

    WTD_overall_pinned=[WTD_overall_pinned;WTD_year_pinned];
    oFCH4_overall_pinned=[oFCH4_overall_pinned;oFCH4_year_pinned];
    STemp_overall_pinned=[STemp_overall_pinned;STemp_year_pinned];
    NDVI_overall_pinned=[NDVI_overall_pinned;NDVI_year_pinned];

    % interpolate between data points

    interpolated_DT_year=[DT_year(1):1:DT_year(end)]';
    interpolated_STemp_year=interp1(DT_year,STemp_year,interpolated_DT_year,'linear','extrap');
    interpolated_WTD_year=interp1(DT_year,WTD_year,interpolated_DT_year,'linear','extrap');
    interpolated_NDVI_year=interp1(DT_year,NDVI_year,interpolated_DT_year,'linear','extrap');
    
    % overall interpolation
    interpolated_DT_cumulative=[DT_cumulative(1):1:DT_cumulative(end)]';
    interpolated_DT_overall=[interpolated_DT_overall;interpolated_DT_cumulative];
    interpolated_STemp_overall=[interpolated_STemp_overall;interpolated_STemp_year];
    interpolated_WTD_overall=[interpolated_WTD_overall;interpolated_WTD_year];
    interpolated_NDVI_overall=[interpolated_NDVI_overall;interpolated_NDVI_year];

    interpolated_DT_year_pinned=[DT_year_pinned(1):1:DT_year_pinned(end)]';
    interpolated_STemp_year_pinned=interp1(DT_year_pinned,STemp_year_pinned,interpolated_DT_year_pinned,'linear','extrap');
    interpolated_WTD_year_pinned=interp1(DT_year_pinned,WTD_year_pinned,interpolated_DT_year_pinned,'linear','extrap');
    interpolated_NDVI_year_pinned=interp1(DT_year_pinned,NDVI_year_pinned,interpolated_DT_year_pinned,'linear','extrap');

    % use shifted data in interpolation
    interpolated_DT_cumulative_pinned=[DT_cumulative_pinned(1):1:DT_cumulative_pinned(end)]';
    interpolated_DT_overall_pinned=[interpolated_DT_overall_pinned;interpolated_DT_cumulative_pinned];
    interpolated_STemp_overall_pinned=[interpolated_STemp_overall_pinned;interpolated_STemp_year_pinned];
    interpolated_WTD_overall_pinned=[interpolated_WTD_overall_pinned;interpolated_WTD_year_pinned];
    interpolated_NDVI_overall_pinned=[interpolated_NDVI_overall_pinned;interpolated_NDVI_year_pinned];

    TCH4_year=cumtrapz(DT_cumulative_pinned,oFCH4_year_pinned);

    if isempty(TCH4_overall)
        TCH4_overall = TCH4_year;
    else
        TCH4_overall = [TCH4_overall; TCH4_overall(end) + TCH4_year];
    end

end

MSTemp=mean(STemp_overall);

%%  parameter optimisation

% [kp, p1, ko, p2, Q10p, Q10o, zb, p3, kebpt, tau_NDVI];

params0=[1e0, 1e0, 2e2, 1e-1, 3e0, 1.5e0, -1e2, 1, 1e-2, 15]; % initial guess
lb=[1e-2, 0e0, 1e1, 1e-2, 2.5e0, 1e0, -1.5e2, 0, 5e-4, 5];% lower bound
ub=[1e2, 5e0, 2e2, 2e-1, 20e0, 2e0, -5e1, 5, 5e-0, 30]; % upper bound

DCH4=1.3;

% global algorithm locates near global minima (only use actual data points)
objective_global=@(p) methane_objective(p,oFCH4_overall,DT_cumulative_overall,interpolated_WTD_overall,interpolated_STemp_overall,interpolated_DT_overall,MSTemp,interpolated_NDVI_overall,DCH4);
ga_opts = optimoptions('ga','Display','iter','UseParallel',true,'MaxGenerations',2500,'PopulationSize',100,'CrossoverFraction',0.8,'MutationFcn',@mutationadaptfeasible,'EliteCount',5,'MaxStallGenerations',50,...
    'FunctionTolerance',1e-6,'ConstraintTolerance',1e-6);
[params_ga,fval_ga]=ga(objective_global,length(params0),[],[],[],[],lb,ub,[],ga_opts);
fprintf('Final error (objective function value): %.6f\n',fval_ga);

best_params=params_ga;
param_names={'kp';'p1';'ko';'p2';'Q10p';'Q10o';'zb';'p3';'kebpt';'tau_NDVI'};
param_table=table(param_names, best_params','VariableNames',{'Parameter','Value'});
disp(param_table);

% have now obtained optimised parameters for wetland

%% run optimised model

% Initialise results
final_time=[];
methane_emission_rate=[];
estimated_methane_emission_rate=[];
predicted_methane_emission_at_depth=[];

yic=zeros(1,4);
Tsol=[];
Ysol=[];

% extract optimised parameters
kp=best_params(1);
p1=best_params(2);
ko=best_params(3);
p2=best_params(4);
Q10p=best_params(5);
Q10o=best_params(6);
zb=best_params(7);
p3=best_params(8);
kebpt=best_params(9);
tau_NDVI=round(best_params(10));


% shift NDVI input based on optimised tau
t_shifted=interpolated_DT_overall_pinned-tau_NDVI;
t_shifted_clamped=min(max(t_shifted,interpolated_DT_overall_pinned(1)),interpolated_DT_overall_pinned(end));
NDVI_shifted=interp1(interpolated_DT_overall_pinned,interpolated_NDVI_overall_pinned,t_shifted_clamped,'linear');

for i=1:length(interpolated_DT_overall_pinned)-1 % break solver up into intervals between observations

    zcurr=interpolated_WTD_overall_pinned(i);
    STemp=interpolated_STemp_overall_pinned(i);
    NDVI=NDVI_shifted(i);
    t0=interpolated_DT_overall_pinned(i);
    t1=interpolated_DT_overall_pinned(i+1);

    optionsode=odeset('RelTol',1e-3,'AbsTol',1e-6);
    [tsol,ysol]=ode15s(@(t,y) methane_differential_equation(t,y,zcurr,STemp,Q10p,Q10o,kp,zb,p1,ko,p2,DCH4,MSTemp,NDVI,p3,kebpt),[t0 t1],yic,optionsode);

    % Store results
    Tsol=[Tsol;tsol];
    Ysol=[Ysol;ysol];

    % new IC
    yic=ysol(end,:);
end

save('wetland_data_P1_final.mat', 'Tsol', 'Ysol', 'DT_cumulative_overall', 'oFCH4_overall','WTD_overall', 'STemp_overall', 'NDVI_overall', 'interpolated_DT_overall', ...
 'interpolated_NDVI_overall', 'tau_NDVI', 'fval_ga', 'DT_cumulative_pinned_overall','TCH4_overall', 'interpolated_DT_overall_pinned', 'interpolated_NDVI_overall_pinned','best_params','param_table');

%% functions

function error=methane_objective(params,oFCH4,DT_year,interpolated_WTD,interpolated_STemp,interpolated_DT_year,MSTemp,interpolated_NDVI,DCH4)

% extract parameters 
kp=params(1);
p1=params(2);
ko=params(3);
p2=params(4);
Q10p=params(5);
Q10o=params(6);
zb=params(7);
p3=params(8);
kebpt=params(9);
tau_NDVI=round(params(10));

t_shifted=interpolated_DT_year-tau_NDVI;
t_shifted_clamped=min(max(t_shifted,interpolated_DT_year(1)),interpolated_DT_year(end));
NDVI_shifted=interp1(interpolated_DT_year,interpolated_NDVI,t_shifted_clamped,'linear');

% fixed parameters
mFCH4=[];
yic=zeros(1,4);

% solve the ODE system
pFCH4=zeros(size(interpolated_DT_year));

for i=1:length(interpolated_DT_year)

    t0=interpolated_DT_year(i);
    zcurr=interpolated_WTD(i); 
    STemp=interpolated_STemp(i);
    NDVI=NDVI_shifted(i);
    t1=t0+1;

    % Solve ODE
    options=odeset('RelTol',1e-3,'AbsTol',1e-6);
    [tsol,ysol]=ode15s(@(t,y) methane_differential_equation(t,y,zcurr,STemp,Q10p,Q10o,kp,zb,p1,ko,p2,DCH4,MSTemp,NDVI,p3,kebpt),[t0 t1],yic,options);

    % Store prediction
    e_rate=diff(ysol(:,2))./diff(tsol);
    pFCH4(i)=mean(e_rate);

    if ismember(t0,DT_year)==1
        mFCH4=[mFCH4;pFCH4(i)];
    end

    % Update for next iteration
    yic=ysol(end,:);
end

%% standard error measures

RMSE=sqrt(mean((mFCH4-oFCH4).^2)); % RMSE

error=RMSE/std(oFCH4);
end

function fval=methane_differential_equation(t,y,zcurr,STemp,Q10p,Q10o,kp,zb,p1,ko,p2,DCH4,MSTemp,NDVI,p3,kebpt)
MCH4s=y(1);
MCH4e=y(2);
MCH4p=y(3);
MCH4o=y(4);

%% methane production

fbiop=(((1+NDVI)/2)^p3); % production dependence on NDVI

if  STemp>0 && STemp<=30 % production temperature dependence
    fTempp=Q10p^((STemp-MSTemp)/10)/(Q10p^((30-MSTemp)/10));
elseif STemp<=0
    fTempp=0;
elseif STemp>30
    fTempp=1;
end

if zcurr>=0 % production dependence on water table depth
    fwtp=(-zb/(zcurr-zb))^p1;
else
    fwtp=((zcurr-zb)/(-zb));
end

PCH4=kp*fwtp*fbiop*fTempp; % production term

%%  methane oxidation

if STemp>0 && STemp<=30  % oxidation temperature dependence
    fTempo=Q10o^((STemp-MSTemp)/10)/(Q10o^((30-MSTemp)/10));
elseif STemp<=0
    fTempo=0;
elseif STemp>30
    fTempo=1;
end

fwto=exp(-p2*(zcurr-zb)); % oxidation dependence on water table

koxCH4=ko*fTempo*fwto; % oxidation term

%% methane emissions

kdCH4=DCH4/(zcurr-zb)^2; % methane diffusion

keCH4=kdCH4+kebpt; % ebullition and plant transport

%% ODE system
dMCH4sdt=PCH4-koxCH4*MCH4s-keCH4*MCH4s;
dMCH4edt=keCH4*MCH4s;
dMCH4pdt=PCH4;
dMCH4odt=koxCH4*MCH4s;

if STemp<=0
    dMCH4sdt=0;
    dMCH4edt=0;
    dMCH4pdt=0;
    dMCH4odt=0;
end

fval=[dMCH4sdt;dMCH4edt;dMCH4pdt;dMCH4odt];
end

