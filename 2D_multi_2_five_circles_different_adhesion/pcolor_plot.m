clear;
clc;

% % scheme1 = 'linear';
% scheme1 = 'nonlinear';
% 
% % scheme2 = '_1st';   % First-order scheme
% % scheme2 = '_2cn';   % Second-order CN scheme
% scheme2 = '_bdf2';  % Second-order BDF scheme
% 
% scheme = [scheme1 , scheme2];
% 
% dirname = '_CAC_Vesicles_data_LM_three_circles';
% dirname = [scheme,dirname];
% 
% datadir = [dirname,'/data'];
% figdir  = [dirname,'/',dirname];

% dirname = 'ex19_Vesicles_BDF_data_five_circles_diff_multi_2';
dirname = 'ex19_Vesicles_BDF_data_500_five_circles_diff_multi_2';
% dirname = 'ex19_Vesicles_BDF_data_0_five_circles_diff_multi_2';


datadir = [dirname,'/data'];
figdir  = [dirname,'/'];

N  = 128;
Nx = N;
Ny = N;

domain.left   = 0;
domain.right  = 2*pi;
domain.bottom = 0;
domain.top    = 2*pi;

Lx = (domain.right - domain.left)/2;
wx = @(x) Lx*x + (domain.right + domain.left)/2;
Ly = (domain.top   - domain.bottom)/2;
wy = @(y) Ly*y + (domain.top + domain.bottom)/2;

Kpx = 2*Nx - 1;
[nodex, weigx] = legslb(Kpx);

Kpy = 2*Ny - 1;
[nodey, weigy] = legslb(Kpy);

[X, Y] = ndgrid(wx(nodex), wy(nodey));

figure(5)
% for t= 0:0.4:20
% for t= [0 3.6 6 8 20 ]
for t= [0 0.8 1.6 3.6 20 ]
% for t = 3.6
    t
    ssp_a = [datadir '/phi_a_t=' num2str(t) '.txt'];
    phi_a = load(ssp_a);
    phi_a = reshape(phi_a,Kpx,Kpy);

    ssp_b = [datadir '/phi_b_t=' num2str(t) '.txt'];
    phi_b = load(ssp_b);
    phi_b = reshape(phi_b,Kpx,Kpy);


%     subplot(1,2,1)
    s=pcolor(X,Y,phi_a-phi_b);
    s.FaceColor='interp';
    s.EdgeColor='interp';
%     view(0,90);
    colormap jet;
%     colormap viridis;
    axis square;
    axis tight;
    axis off;

%     subplot(1,2,2)
%     s=pcolor(lap_diff(phi,k2));
%     s.FaceColor='interp';
%     s.EdgeColor='interp';
% %     view(0,90);
%     colormap gray;
%     axis square;
    % axis tight;
    % axis off;
    % colorbar('Position',[0.845 0.18 0.03 0.66],'Fontsize',15);
    caxis([-0.7 0.7])
if t == 20
    colorbar('Position',[0.845 0.18 0.03 0.66],'Fontsize',15);
    % caxis([-2 2])
end
    % colorbar off;
    
    drawnow;
    
%     figname = [figdir '/phi_t=' num2str(t) '.eps'];
%     print(figname,'-depsc2', '-r120')

    figname = ['C:\Users\Administrator\Desktop\figure_vesicle_03_multi_vesicles\2D_multi_2_five_diff_0_circles_phi_t=' num2str(t) '.png'];
    % figname = ['C:\Users\Administrator\Desktop\figure_vesicle_03_multi_vesicles\2D_multi_2_five_diff_circles_phi_t=' num2str(t) '.png'];
    % figname = ['C:\Users\Administrator\Desktop\figure_vesicle_03_multi_vesicles\2D_multi_2_five_diff_500_circles_phi_t=' num2str(t) '.png'];
    % print(figname,'-dpng', '-r300')
end


