close all;
clear; clc;

% add path
addpath('../','-begin');

% Space: Domain and N
domain.left   = 0;
domain.right  = 2*pi;
domain.bottom = 0;
domain.top    = 2*pi;

% Lx = domain.right - domain.left;
% Ly = domain.top   - domain.bottom;

% Parameters
para.M_a = 0.1;
para.M_b = 0.1;
para.M_c = 0.1;
para.C_ab = 500;
para.C_ba = 500;
para.C_ac = 500;
para.C_ca = 500;
para.C_bc = 500;
para.C_cb = 500;
para.epsilon = 0.06;
para.alpha = 1e-12;
para.S1 = 10;
para.S2 = 10;
para.S3 = 2;

para.name = 'ex19_Vesicles_BDF_data_three_circles_multi_3';

PDE = 'data2';

if 1 == strcmp(PDE,'data2')
    N  = 128;
    T = 8;
    array = 3;
    dt_array = 0.01./2.^array';
    pde = ex02_Vesicles_data(para);
end

Nx = N;
Ny = N;

% Time: dt T
t0 = 0;
tsave = 0.02*T;

maxIt = length(dt_array);

%% option
option.plotflag   = 0;
option.printflag  = 1;
option.vtkflag    = 0;
option.saveflag   = 1;
option.savefinal  = 0;
option.energyflag = 1;
option.tol = 1e-14;
option.tolit = 1e-11;
option.maxit = 2000;

%% Run:
delete *.mat
if ~isfield(pde,'exactphi') || ~isfield(pde,'rhsf')
    for k = 1:maxIt
        dt = dt_array(k);
        time = struct('T',T,'t0',t0,'dt',dt,'tsave',tsave);
        multi_3_CAC_Vesicles_LGA_2D_BDF_RLM_LM(pde,domain,Nx,Ny,time,option);
    end
end

%% Original energy
figure;
hold on;
lineType = {'-','-','-','-' ,'-','b-','-','-','-','-k','-b'};
for k = 1:maxIt
    energy=load([pde.name,'_dt_',num2str(dt_array(k)),'_energy.txt']);
    tmp = 1;
    plot(energy(tmp:1:end,1),energy(tmp:1:end,2),char(lineType(k)),'LineWidth',2.5);
    legend_str{k} = ['$',num2str(k),':\delta t = 0.01/2^',num2str(array(k)),'$'];
end
h = legend(legend_str,'box','off','interpreter','latex');
% set(h,'interpreter','latex');
xlabel('Time','Fontsize',24);ylabel('Original Energy','Fontsize',24,'interpreter','latex');
% xlim([0,1.5])
% % ylim([-130,-30]) %SAV
% ylim([2,14])
% % yticks([0:2:20])
set(gca,'FontSize',22);
set(gca,'linewidth',1.8)
% set(gca,'xtick',0:0.2:T);
% set(gca,'ytick',3:0.1:4);
grid on;
box on;
figure_FontSize=24;
set(get(gca,'XLabel'),'FontSize',figure_FontSize);
set(get(gca,'YLabel'),'FontSize',figure_FontSize);
set(findobj('FontSize',10),'FontSize',figure_FontSize); %这4句是将字体大小改为8号字，在小图里很清晰

% figname1 = ['C:\Users\Administrator\Desktop\picture_science\multi2_SAV_Original_energy','.png'];
% print(figname1,'-dpng', '-r300')

% figname1 = ['C:\Users\Administrator\Desktop\picture_science\multi2_MSAV_Original_energy','.png'];
% print(figname1,'-dpng', '-r300')

%% Modified energy
figure;
hold on;
lineType = {'-','-','-','-' ,'-','b-','-','-','-','-k','-b'};
for k = 1:maxIt
    energy=load([pde.name,'_dt_',num2str(dt_array(k)),'_energy.txt']);
    tmp = 1;
    plot(energy(tmp:1:end,1),energy(tmp:1:end,3),char(lineType(k)),'LineWidth',2.5);
    legend_str{k} = ['$',num2str(k),':\delta t = 0.01/2^',num2str(array(k)),'$'];
end
h = legend(legend_str,'box','off','interpreter','latex');
% set(h,'interpreter','latex');
xlabel('Time','Fontsize',24);ylabel('Modified Energy','Fontsize',24,'interpreter','latex');
% xlim([0,1.5])
% % ylim([-130,-30]) %SAV
% ylim([2,14])
% % yticks([2:2:14])
set(gca,'FontSize',22);
set(gca,'linewidth',1.8)
% set(gca,'xtick',0:0.5:T);
% set(gca,'ytick',2:2:14);
grid on;
box on;
figure_FontSize=24;
set(get(gca,'XLabel'),'FontSize',figure_FontSize);
set(get(gca,'YLabel'),'FontSize',figure_FontSize);
set(findobj('FontSize',10),'FontSize',figure_FontSize); %这4句是将字体大小改为8号字，在小图里很清晰

% figname2 = ['C:\Users\Administrator\Desktop\picture_science\multi2_SAV_Modified_energy','.png'];
% print(figname2,'-dpng', '-r300')

% figname2 = ['C:\Users\Administrator\Desktop\picture_science\multi2_MSAV_Modified_energy','.png'];
% print(figname2,'-dpng', '-r300')

%% mass and surface
figure;
hold on;
% lineType = {'.-', 's-','*-','o-','+-' ,'.-' ,'--k',':','-b'};
% lineType = {'>-', 's-','*-','o-','+-' ,'.-' ,'--k','-b'};
% lineType = {'>-', 's-','*-','o-','+-' ,'.-' ,'--k','-b'};

lineType = {'-','-','-','-' ,'-','b-','-','-','-','-k','-b'};
for k = 1:maxIt
    mass=load([pde.name,'_dt_',num2str(dt_array(k)),'_mass.txt']);
%     energy=load([pde.name,'_dt_',num2str(dt_array(k)),'_mass.txt']);
    tmp = 1;
    plot(mass(tmp:1:end,1),abs((mass(tmp:1:end,3)-mass(1,3))./mass(1,3)),char(lineType(k)),'LineWidth',2.5);
    legend_str{k} = ['$',num2str(k),':\delta t = 0.01/2^',num2str(array(k)),'$'];
end
h = legend(legend_str,'box','off','interpreter','latex');
% set(h,'interpreter','latex');
xlabel('Time','Fontsize',24);ylabel('Ratio of Surface Area Difference','Fontsize',0.5,'interpreter','latex');
% xlim([0,1.5])
% ylim([0,1e-2])
% ylim([6490,6650]
% % yticks([0:2:20])
set(gca,'FontSize',22);
set(gca,'linewidth',1.8)
% set(gca,'xtick',0:0.2:T);
% set(gca,'ytick',3:0.1:4);
grid on;
box on;

figure_FontSize=24;
set(get(gca,'XLabel'),'FontSize',figure_FontSize);
set(get(gca,'YLabel'),'FontSize',18);
set(findobj('FontSize',10),'FontSize',figure_FontSize); %这4句是将字体大小改为8号字，在小图里很清晰

% figname3 = ['C:\Users\Administrator\Desktop\picture_science\multi2_SAV_surface_ratio','.png'];
% print(figname3,'-dpng', '-r300')

% figname3 = ['C:\Users\Administrator\Desktop\picture_science\multi2_MSAV_surface_ratio','.png'];
% print(figname3,'-dpng', '-r300')


%% xi and eta
% xi
figure;
hold on;
lineType = {'-','--','-.',':','s-','o-','*-','>-'};
for k = 1:length(dt_array)
    xi_data = load([pde.name,'_dt_',num2str(dt_array(k)),'_xi_eta.txt']);
    plot(xi_data(15:end,1), xi_data(15:end,2), char(lineType(k+2)), 'LineWidth', 3);
    plot(xi_data(15:end,1), xi_data(15:end,3), char(lineType(k+1)), 'LineWidth', 3);
    plot(xi_data(35:end,1), xi_data(35:end,4), char(lineType(k)), 'LineWidth', 3);
    % plot(xi_data(:,1), xi_data(:,2), char(lineType(k)), 'LineWidth', 2);
    % plot(xi_data(:,1), xi_data(:,3), char(lineType(k)), 'LineWidth', 2);
    legend_str{3*k-2} = ['$\xi^n_a:\delta t = 0.01/2^',num2str(array(k)),'$'];
    legend_str{3*k-1} = ['$\xi^n_b:\delta t = 0.01/2^',num2str(array(k)),'$'];
    legend_str{3*k}   = ['$\xi^n_c:\delta t = 0.01/2^',num2str(array(k)),'$'];
end
h = legend(legend_str, 'box', 'off', 'interpreter', 'latex');
% set(h, 'FontSize', 14);
xlabel('Time','Fontsize',24);ylabel('Lagrange multiplier $\xi^n_i$','Fontsize',24,'interpreter','latex');
% xlim([0,1.5])
% ylim([0,1e-2])
% xlabel('Time $t$', 'Fontsize', 20, 'interpreter', 'latex');
% ylabel('$\xi$', 'Fontsize', 24, 'interpreter', 'latex');
set(gca, 'FontSize', 22);
set(gca, 'linewidth', 1.8);
grid on;
box on;
figure_FontSize=24;
set(get(gca,'XLabel'),'FontSize',figure_FontSize);
set(get(gca,'YLabel'),'FontSize',figure_FontSize);
set(findobj('FontSize',10),'FontSize',figure_FontSize);

figname1 = ['C:\Users\Administrator\Desktop\figure_vesicle_03_multi_vesicles\multi_3_three_circles_xi','.png'];
% print(figname1,'-dpng', '-r300')

%% eta
figure;
hold on;
lineType = {'-','--','-.',':','s-','o-','*-','>-'};
for k = 1:length(dt_array)
    eta_data = load([pde.name,'_dt_',num2str(dt_array(k)),'_xi_eta.txt']);
    plot(eta_data(:,1), abs(eta_data(:,5)-1), char(lineType(k)), 'LineWidth', 3);
    legend_str{k} = ['$|\zeta^n-1|:\delta t = 0.01/2^',num2str(array(k)),'$'];
end
h = legend(legend_str, 'box', 'off', 'interpreter', 'latex');
% set(h, 'FontSize', 14);
xlabel('Time','Fontsize',24);ylabel('$|\zeta^n-1|$','Fontsize',24,'interpreter','latex');
% xlim([0,1.5])
% ylim([0.9997,1.0003])
% xlabel('Time $t$', 'Fontsize', 20, 'interpreter', 'latex');
% ylabel('$\eta$', 'Fontsize', 24, 'interpreter', 'latex');
set(gca, 'FontSize', 22);
set(gca, 'linewidth', 1.8);
grid on;
box on;
figure_FontSize=24;
set(get(gca,'XLabel'),'FontSize',figure_FontSize);
set(get(gca,'YLabel'),'FontSize',figure_FontSize);
set(findobj('FontSize',10),'FontSize',figure_FontSize);

figname_eta = ['C:\Users\Administrator\Desktop\figure_vesicle_03_multi_vesicles\multi_3_three_circles_zeta','.png'];
print(figname_eta, '-dpng', '-r300');