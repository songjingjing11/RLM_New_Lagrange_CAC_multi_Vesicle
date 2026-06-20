close all;
clear;
clc;

% dirname = 'ex16_BDF2_Vesicles_data';
% dirname = 'ex16_BDF2_Vesicles_data_SAV';
% dirname = 'ex16_50_BDF2_Vesicles_data';
% dirname = 'ex16_50_BDF2_Vesicles_data_SAV';
% dirname = 'ex16_100_BDF2_Vesicles_data';
% dirname = 'ex16_100_BDF2_Vesicles_data_SAV';
% dirname = 'ex16_500_BDF2_Vesicles_data';
% dirname = 'ex16_500_BDF2_Vesicles_data_SAV';
% dirname = 'ex19_Vesicles_BDF_data_eight_circles_FFT_multi_2';
dirname = 'ex19_Vesicles_BDF_data_50_eight_circles_FFT_multi_2';

% t = [0 0.08 0.4 1 ];
% t = 0:0.04:2;


datadir = [dirname,'/data'];
figdir  = [dirname,'/',dirname];

Nx = 64; 
Ny = Nx;
Nz = Nx;
domain.xleft   =  0;
domain.xright  = 2*pi;
domain.yleft   =  0;
domain.yright  = 2*pi;
domain.zleft   =  0;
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

% X = load([datadir, '/X.txt']);
% Y = load([datadir, '/Y.txt']);

figure(1)
% for t= [0 0.48 1.28 2.88 4 ]
% for t = 0:0.08:8
    for t=0.16
    t

    figure(1)
    clf

    ssp_a = [datadir '/phi_a_t=' num2str(t) '.txt'];
    phi_a = load(ssp_a);
    % phi_a = reshape(phi_a,Nx,Ny,Nz);

    ssp_b = [datadir '/phi_b_t=' num2str(t) '.txt'];
    phi_b = load(ssp_b);
    % phi_b = reshape(phi_b,Nx,Ny,Nz);

    phi = reshape(phi_a-phi_b,Nx,Ny,Nz);    
    p0 = patch(isosurface(xx,yy,zz,phi,0.001));
    set(p0,'FaceColor','red', 'EdgeColor','none');
    hold on
    p0 = patch(isosurface(xx,yy,zz,phi,-0.001));
    set(p0,'FaceColor','blue', 'EdgeColor','none');

    % p0 = patch(isosurface(xx,yy,zz,phi_a-phi_b,0));
    % set(p0,'FaceColor','red', 'EdgeColor','none');

    daspect([1 1 1]); 
    camlight;  
    lighting phong;

%     subplot(1,2,1)
    % s=pcolor(xx,yy,phi_a-phi_b);
    % s.FaceColor='interp';
    % s.EdgeColor='interp';
%     view(0,90);
    % colormap jet;
%     colormap viridis;
    axis square;
    axis tight;
    % axis off;
%     subplot(1,2,2)
%     s=pcolor(lap_diff(phi,k2));
%     s.FaceColor='interp';
%     s.EdgeColor='interp';
% %     view(0,90);
%     colormap gray;
%     axis square;
%     axis tight;
%     axis off;

    xlim([0, 2*pi])
    ylim([0, 2*pi])
    zlim([0, 2*pi])
    box on; 

    view(-161,16);

    ax = gca;
    c = ax.Color;
    ax.Color = [0.30,0.75,0.90];
% 
%     caxis([-0.7 0.7])
% if t == 8
%     colorbar('Position',[0.845 0.18 0.03 0.66],'Fontsize',15);
% end
%     colorbar off;

    set(gca,'xtick',[])
    set(gca,'ytick',[])
    set(gca,'ztick',[])
    
    drawnow;
    set(gcf, 'InvertHardCopy', 'off');
    set(0,'defaultfigurecolor','w') 
    
%     figname = [figdir '/phi_t=' num2str(t) '.eps'];
%     print(figname,'-depsc2', '-r120')

    figname = ['C:\Users\Administrator\Desktop\figure_vesicle_03_multi_vesicles\3D_multi_2_eight_circles_50_phi_t=' num2str(t) '.png'];
    % print(figname,'-dpng', '-r300')
end


