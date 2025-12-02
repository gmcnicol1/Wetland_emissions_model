clc;
clear all;
close all;
format long;
beep off;

%% Define fixed parameters
zcurr=-25;
NDVI=0.5;
t0=0;
t1=500;
STemp=15;
MSTemp=10;
DCH4=1.3;

%% Morris method set up 

p=10; 
values=linspace(0,1,p); 
delta=1/(p-1); % Morris step in normalized space
num_trajectories=100; % number of trajectories
num_params=10; % number of variables

% Generate unique baseline points
row_baseline=zeros(0,num_params); 
while size(row_baseline,1)<num_trajectories
    new_row=values(randi(p,1,num_params)); 
    if ~ismember(new_row,row_baseline,'rows')
        row_baseline = [row_baseline; new_row];
    end
end

X_baseline=row_baseline;

% Preallocate matrices
X_new=zeros(num_trajectories*(num_params+1), num_params);
perms_all=zeros(num_trajectories, num_params);

% Generate Morris trajectories
for t=1:num_trajectories
    base_sample=X_baseline(t,:);
    X_new((t-1)*(num_params+1)+1,:)=base_sample;
    current_point=base_sample;

    perm=randperm(num_params);       
    perms_all(t,:)=perm;

    for i=1:num_params
        j=perm(i);
        new_point=current_point;

        direction=sign(randn);  % +1 or -1 with equal probability
        step=direction*delta;

        % If step would go out of bounds, flip
        if (current_point(j)+step>1)||(current_point(j)+step<0)
            step=-step;
        end

        new_point(j)=current_point(j)+step;
        current_point=new_point;

        X_new((t-1)*(num_params+1)+i+1,:)=current_point;
    end

end

%% Sensitivity analysis

% parameter bounds [kp, p1, ko, p2, Q10p, Q10o, zb, p3, kebpt, tau_NDVI];

p0=[1e0, 1e0, 2e2, 1e-1, 5e0, 1.5e0, -1e2, 1, 5e-2, 15]; % initial guess
lb=0.75*p0;
ub=1.25*p0;

delta_rescale=(ub-lb)*delta;
%% Investigate Morris index as a function of water table depth

z_range=-25:5:200; % water table depths
MI_vs_z=zeros(length(z_range), num_params); % store MI at each depth

fprintf('Computing Morris index over %d water table depths...\n', length(z_range));

for zi = 1:length(z_range)
    zcurr_local = z_range(zi);
    EE_depth=zeros(num_trajectories,num_params); % elementary effects
    EErel_depth=zeros(num_trajectories,num_params); % elementary effects

    for t=1:num_trajectories

        base_index=(t-1)*(num_params+1)+1;
        current_params=X_new(base_index,:);

        current_params_rescale=current_params.*(ub-lb)+lb;

        current_output=run_model(current_params_rescale,zcurr_local,STemp,MSTemp,NDVI,DCH4,t0,t1);

        perm=perms_all(t,:); % use the stored permutation

        for i=1:num_params

            j=perm(i); % index of the parameter changed
            next_index=base_index+i;
            next_params=X_new(next_index,:);
            next_params_rescale=next_params.*(ub-lb)+lb;

            next_output=run_model(next_params_rescale,zcurr_local,STemp,MSTemp,NDVI,DCH4,t0,t1);

            delta_real=delta_rescale(j);
            EE_depth(t,j)=(next_output-current_output)/delta_real;
            EErel_depth(t,j)=((next_output-current_output)/current_output)/((next_params_rescale(j)-current_params_rescale(j))/current_params_rescale(j));

            current_params=next_params;
            current_output=next_output;
        end
    end
    % Compute sensitivity indices
    mu=mean(EE_depth,1)'; % mean effect (importance)
    muabs=mean(abs(EE_depth),1)'; % absolute mean effect (importance)
    sigma=std(EE_depth,1)'; % standard deviation of effect (interactions/non-linearity)
    MI_vs_z(zi,:)=sqrt(mu.^2 + sigma.^2); % compute MI for this depth

    % Compute rel sensitivity indices
    murel=mean(EErel_depth,1)'; % mean effect (importance)
    muabsrel=mean(abs(EErel_depth),1)'; % absolute mean effect (importance)
    sigmarel=std(EErel_depth,1)'; % standard deviation of effect (interactions/non-linearity)
    MIrel_vs_z(zi,:) = sqrt(murel.^2 + sigmarel.^2); % compute MI for this depth

end

save('Morris_strength_variable_depth_emissions.mat','MI_vs_z','MIrel_vs_z','z_range');

%% Model functions
function methane_emission=run_model(params,zcurr,STemp,MSTemp,NDVI,DCH4,t0,t1)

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

yic=zeros(1,4);
options=odeset('RelTol',1e-6,'AbsTol',1e-8);
[tsol,ysol]=ode15s(@(t,y) methane_differential_equation(t,y,zcurr,STemp,Q10p,Q10o,kp,zb,p1,ko,p2,DCH4,MSTemp,NDVI,p3,kebpt),[t0 t1],yic,options);

% Return final methane emission rate
methane_emission=(ysol(end,2)-ysol(end-1,2))/(tsol(end)-tsol(end-1));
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

PCH4=kp*fwtp*fbiop*fTempp;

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

keCH4=kdCH4+kebpt;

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
