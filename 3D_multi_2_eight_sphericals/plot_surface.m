clear;
clc;
clf;
close all;

    sch1 = 'MSAV';
    % sch1 = 'CSAV';

%     sch2 = '_1st'; 
    sch2 = '_bdf2';

    % sch3 = 'MSAV';
    sch3 = 'RLM';

%     sch4 = '_1st'; 
    sch4 = '_bdf2';
    scheme1 = [sch1 , sch2];
    scheme2 = [sch3 , sch4];


pdename1 = [scheme1,'_ex02_Vesicles_data';];
pdename2 = [scheme2,'_ex02_Vesicles_data';];
% pdename3 = [scheme3,'_ex02_Vesicles_data';];

para.S1 = 10;
para.S2 = 10;
para.S3 = 2;

N  = 64;
Nx = N; 
Ny = N;
Nz = N;
domain.xleft   = 0;
domain.xright  = 2*pi;
domain.yleft   = 0;
domain.yright  = 2*pi;
domain.zleft   = 0;
domain.zright  = 2*pi;
Lx = domain.xright - domain.xleft;
Ly = domain.yright - domain.yleft;
Lz = domain.zright - domain.zleft;
hx = Lx/Nx;
hy = Ly/Ny;
hz = Lz/Nz;

x  = domain.xleft + hx*(0:Nx-1);
y  = domain.yleft + hy*(0:Ny-1);
z  = domain.zleft + hz*(0:Nz-1);

[xx,yy,zz] = ndgrid(x,y,z);

[k_x,k_y,k_z,kx,ky,kz,kxx,kyy,kzz,k2,k4] = prepare_fft3_v2(Lx,Ly,Lz,Nx,Ny,Nz);

dt_ref = 0.01./(2.^4);

hold on

lineType ={'k--','b:','r-.','g:.'};

%% mass
mass1=load([pdename1,'_dt_',num2str(dt_ref),'_mass.txt']);
mass2=load([pdename2,'_S1_',num2str(para.S1),'_dt_',num2str(dt_ref),'_mass.txt']);
% mass3=load([pdename3,num2str(dt_ref),'_mass.txt']);
tmp = 1;
% yyaxis right; % 激活右边的轴
   fillcolor1=[0.85, 0.33, 0.10];
   % fillcolor2=[0.93, 0.69, 0.13];
   fillcolor3=[0.00, 0.45, 0.74];
plot(mass1(tmp:1:end,1),abs((mass1(tmp:1:end,3)-mass1(1,3))./mass1(1,3)),'-','LineWidth',2.5,'Color',fillcolor3);
hold on
plot(mass2(tmp:1:end,1),abs((mass2(tmp:1:end,3)-mass2(1,3))./mass2(1,3)),'-','LineWidth',2.5,'Color',fillcolor1);
% hold on
% plot(mass3(tmp:1:end,1),abs((mass3(tmp:1:end,3)-mass3(1,3))./mass3(1,3)),'-','LineWidth',2.5,'Color',fillcolor2);
xlabel('Time','Fontsize',24,'interpreter','latex');ylabel('Ratio of Surface Area Difference','Fontsize',24,'interpreter','latex');
% xlim([0,2])
% ylim([0,6e-4])
% if 1 == strcmp(dirname,'ex17_Vesicles_data_M2_50')
%     ylim([16,16.8])
% end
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
legend('MSAV-BDF','CSAV-BDF','Fontsize',20,'interpreter','latex','box','off');

figname2 = ['C:\Users\Administrator\Desktop\figure_vesicle_03_multi_vesicles\','3deight_globes_surface','.png'];
% print(figname2,'-dpng', '-r300')