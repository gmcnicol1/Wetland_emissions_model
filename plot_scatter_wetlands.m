clear all
close all
format long
clc
beep off

figure(1)
set(gcf,'Position',[100,100,800,600])
hold on

%% permanent
perm_names={'P1','P3','P8'};
perm_colors={[0.85,0.1,0.1]; [0.00,0.25,0.15]; [0.58,0.00,0.83]}; 

all_data_yearly=[]; 
all_model_yearly=[];

for i=1:numel(perm_names)
    name=perm_names{i};
    load(['wetland_data_' name '_30_09_25.mat']); % change depending on name of files

    years_model=floor(Tsol/365);
    years_data=floor(DT_cumulative_pinned_overall/365);
    unique_years=intersect(unique(years_model),unique(years_data));

    model_yearly=zeros(length(unique_years),1);
    data_yearly=zeros(length(unique_years),1);

    for j=1:length(unique_years)
        yr=unique_years(j);
        idx_m=find(years_model==yr);
        idx_d=find(years_data==yr);
        if ~isempty(idx_m)
            model_yearly(j)=Ysol(idx_m(end),2)-Ysol(idx_m(1),2);
        end
        if ~isempty(idx_d)
            data_yearly(j)=TCH4_overall(idx_d(end))-TCH4_overall(idx_d(1));
        end
    end

    scatter(data_yearly,model_yearly,250,'s','filled','MarkerFaceColor',perm_colors{i});
    all_data_yearly = [all_data_yearly; data_yearly(:)];
    all_model_yearly = [all_model_yearly; model_yearly(:)];
end

%% temporary
temp_names={'T5','T6','T9'};
temp_colors = {[0.00,0.85,0.74];[0.2,0.15,0.8]; [1.00, 0.55, 0.00]};  

for i=1:numel(temp_names)
    name=temp_names{i};
    load(['wetland_data_' name '_30_09_25.mat']);

    years_model=floor(Tsol/365);
    years_data=floor(DT_cumulative_pinned_overall/365);
    unique_years=intersect(unique(years_model),unique(years_data));

    model_yearly=zeros(length(unique_years),1);
    data_yearly=zeros(length(unique_years),1);

    for j=1:length(unique_years)
        yr=unique_years(j);
        idx_m=find(years_model==yr);
        idx_d=find(years_data==yr);
        if ~isempty(idx_m)
            model_yearly(j)=Ysol(idx_m(end),2)-Ysol(idx_m(1),2);
        end
        if ~isempty(idx_d)
            data_yearly(j)=TCH4_overall(idx_d(end))-TCH4_overall(idx_d(1));
        end
    end

    scatter(data_yearly,model_yearly,250,'^','filled','MarkerFaceColor',temp_colors{i});
    all_data_yearly=[all_data_yearly; data_yearly(:)];
    all_model_yearly=[all_model_yearly; model_yearly(:)];
end

%% plot
max_val=max(all_data_yearly);
loglog([1e-2,max_val],[1e-2,max_val],'--','Color',[0.5 0.5 0.5],'LineWidth',1.5)

grid on
box on
axis tight
set(gca,'XScale','log','YScale','log','FontSize',28)
xlabel('Observed $M_{e}$ (mg cm$^{-2}$)','Interpreter','latex','FontSize',36)
ylabel('Modelled $M_{e}$ (mg cm$^{-2}$)','Interpreter','latex','FontSize',36)

perm_handles=gobjects(numel(perm_names),1);
for i=1:numel(perm_names)
    perm_handles(i)=plot(nan,nan,'s','MarkerFaceColor',perm_colors{i},'MarkerEdgeColor',perm_colors{i},'MarkerSize',14);
end
temp_handles = gobjects(numel(temp_names),1);
for i=1:numel(temp_names)
    temp_handles(i)=plot(nan,nan,'^','MarkerFaceColor',temp_colors{i},'MarkerEdgeColor',temp_colors{i},'MarkerSize',14);
end
legend([perm_handles; temp_handles],[perm_names temp_names],'Interpreter','Latex','Location','northwest','FontSize',28,'Box','on','NumColumns',2);


