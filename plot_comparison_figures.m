clear all
close all
format long
clc
beep off

%% flux for each wetland
figure(1)
set(gcf,'Units','normalized','Position',[0 0 1 1]);
tiledlayout(3,2,'Padding','compact','TileSpacing','compact');

load('wetland_data_P1_30_09_25.mat')
wetlands={'wetland_data_P1_30_09_25.mat','wetland_data_T5_30_09_25.mat','wetland_data_P3_30_09_25.mat',...
            'wetland_data_T6_30_09_25.mat','wetland_data_P8_30_09_25.mat','wetland_data_T9_30_09_25.mat'};

for i=1:length(wetlands)
    nexttile(i)
    load(wetlands{i});

    if exist('fval_ga', 'var')
        fval_ga_full=fval_ga;
    else
        fval_ga_full=NaN;
    end

    
    t_years=2009+Tsol/365; % Convert time (days since 2009) to calendar years
    plot(t_years,gradient(Ysol(:,2),Tsol),'-','Color',[0 0.4470 0.7410],'LineWidth',2);
    hold on

    scatter(2009+DT_cumulative_overall/365,oFCH4_overall,100,[0.6350 0.0780 0.1840],'x','LineWidth',2);
    set(gca,'FontSize',30);
    xlabel('Year','Interpreter','latex','FontSize',30);
    ylabel('$f_e$ (mg cm$^{-2}$ d$^{-1})$','Interpreter','latex','FontSize',30);
    xlim([2009 2017]);
    xticks(2009:2017);
end
hold off

%% cumulative emissions

figure(2)
set(gcf,'Units','normalized','Position',[0 0 1 1]);
tiledlayout(3,2,'Padding','compact','TileSpacing','compact');

for i=1:length(wetlands)
    nexttile(i)
    load(wetlands{i});

    t_years_model=2009+Tsol/365;
    t_years_data=2009+DT_cumulative_pinned_overall/365;

    plot(t_years_model,Ysol(:,2),'Color',[0 0.4470 0.7410],'LineWidth',1.5);
    hold on
    plot(t_years_data,TCH4_overall,'Color',[0.6350 0.0780 0.1840],'LineWidth',1.5);

    set(gca,'FontSize',30);
    xlabel('Year','Interpreter','Latex','FontSize',30);
    ylabel('$M_{e}$ (mg cm$^{-2}$)','Interpreter','Latex','FontSize',30);
    xlim([2009 2017]);
    xticks(2009:2017);
    hold off
end

%% relative oxidation/emissions/production

calendar_years=2009:2016;
nYears=numel(calendar_years);

figure(3)
set(gcf,'Units','normalized','Position',[0 0 1 1]);
tiledlayout(3,2,'Padding','compact','TileSpacing','compact');

for i = 1:length(wetlands)
    nexttile(i)
    load(wetlands{i});

    years_model=floor(Tsol/365)+2009; 
    unique_years=intersect(unique(years_model),calendar_years);

    prod_seasonal=zeros(1,numel(unique_years));
    net_seasonal=zeros(1,numel(unique_years));
    ox_seasonal=zeros(1,numel(unique_years));

    for j=1:numel(unique_years)
        yr=unique_years(j);
        idx=find(years_model==yr);
        if ~isempty(idx)
            prod_seasonal(j)=Ysol(idx(end),3)-Ysol(idx(1),3);
            net_seasonal(j)=Ysol(idx(end),2)-Ysol(idx(1),2);
            ox_seasonal(j)=Ysol(idx(end),4)-Ysol(idx(1),4);
        end
    end

    emitted_pct=net_seasonal./prod_seasonal*100;
    oxidized_pct=ox_seasonal./prod_seasonal*100;
    remaining_pct=100-emitted_pct-oxidized_pct;

    stack_data=[emitted_pct(:),oxidized_pct(:),remaining_pct(:)];

    if size(stack_data,1)<nYears
        stack_data(end+1:nYears,:)=0;
    end

    hb=bar(1:nYears,stack_data,'stacked');

    hb(1).FaceColor = [0 0.4470 0.7410];  
    hb(2).FaceColor = [0.8500 0.3250 0.0980]; 
    hb(3).FaceColor = [0.6 0.6 0.6];      
    set(gca,'Fontsize',30)
    xlabel('Year','Interpreter','latex','FontSize',30)
    ylabel('CH$_4$ $(\%)$','Interpreter','latex','FontSize',30)

    if contains(wetlands{i}, 'T5')
    legend({'Emitted','Oxidised','Remaining'},'Interpreter','latex','FontSize',22,'Location','northwest')
    end
    grid on
    ylim([0 100])

    xticks(1:nYears)
    xticklabels(arrayfun(@num2str, calendar_years, 'UniformOutput', false))
end