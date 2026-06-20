clear;
clc;
clf;
close all;

    sch1 = 'MSAV';
    % sch1 = 'CSAV';

%     sch2 = '_1st'; 
    sch2 = '_bdf2';

    % sch3 = 'MSAV';
    sch3 = 'CSAV';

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

newcolors = [
        0   0.447000000000000   0.741000000000000
        0.850000000000000   0.325000000000000   0.098000000000000
        0.929000000000000   0.694000000000000   0.125000000000000
        0.301000000000000   0.745000000000000   0.933000000000000
        0.266000000000000   0.574000000000000   0.188000000000000
        0.494000000000000   0.184000000000000   0.556000000000000
        0.635000000000000   0.078000000000000   0.184000000000000
        ];


% figure(1)
% subplot(2,1,1)
%% energy 
energy1=load([pdename1,'_dt_',num2str(dt_ref),'_energy.txt']);
energy2=load([pdename2,'_S1_',num2str(para.S1),'_dt_',num2str(dt_ref),'_energy.txt']);
% energy3=load([pdename3,num2str(dt_ref),'_energy.txt']);
tmp = 1;
% yyaxis left; % 激活左边的轴

fillcolor1=[0.85, 0.33, 0.10];
fillcolor2=[0.93, 0.69, 0.13];
% fillcolor3=[0.00, 0.45, 0.74];

colororder(newcolors)

plot(energy1(tmp:1:end,1),energy1(tmp:1:end,3),'b-','LineWidth',3);
hold on
plot(energy2(tmp:1:end,1),energy2(tmp:1:end,2),'g-','LineWidth',3.5,'markersize',15,'Color',fillcolor2);
% hold on
% plot(energy3(tmp:1:end,1),energy3(tmp:1:end,2),'r--','LineWidth',3.5,'markersize',15,'Color',fillcolor3);

h = legend('First scheme','Second scheme','box','off','interpreter','latex');

set(h,'interpreter','latex','FontSize',15);
xlabel('Time','Fontsize',20,'interpreter','latex');ylabel('Original Energy','Fontsize',20,'interpreter','latex');
xlim([0,2])
% xlim([0,4])
% ylim([-0.1,1.4])
% % yticks([0:2:20])
set(gca,'FontSize',20);
set(gca,'linewidth',1.8)
% set(gca,'xtick',0:0.2:T);
% set(gca,'ytick',3:0.1:4);
grid on;
box on;
figure_FontSize=20;
% set(get(gca,'XLabel'),'FontSize',figure_FontSize);
% set(get(gca,'YLabel'),'FontSize',figure_FontSize);
set(findobj('FontSize',10),'FontSize',figure_FontSize); %这4句是将字体大小改为8号字，在小图里很清晰
legend('MSAV-BDF','CSAV-BDF','Fontsize',20,'interpreter','latex','box','off');

figname2 = ['D:\桌面\teacher\picture\','3deight_globes_energy_surface','.png'];
% print(figname2,'-dpng', '-r300')