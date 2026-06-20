function [phi_a, phi_b, U, V] = multi_2_CAC_Vesicle_3D_BDF_MSAV(pde,domain,Nx,Ny,Nz,time,option)
% Solve 2D Vesicle model
% Qi Li
% Reference: Chen, Chuanjun, and Xiaofeng Yang. 
% "Efficient Fully Discrete Spectral-Galerkin Scheme for the Volume-Conserved Multi-Vesicular Phase-Field Model of Lipid Vesicles with Adhesion Potential." 
% Communications in Mathematics and Statistics 12.1 (2024): 15-43.
% 10/28/2024
global dt kx ky kz kxx kyy kzz k2 k4 hx hy hz Lx Ly Lz epsilon ... %gamma_a gamma_b 
       C_ab C_ba beta_a beta_b ...
       C0 C1 M S1 S2 S3

if ~exist('option','var'), option = []; end
if ~isfield(option,'tol')
    option.tol = 10^-14;   % default tol
end
if ~isfield(option,'tolit')
    option.tolit = 10^-8;   % default tolit
end
if ~isfield(option,'maxit')
    option.maxit = 2000;   % default maxit
end
if ~isfield(option,'plotflag')
    option.plotflag = 0;   
end
if ~isfield(option,'saveflag')
    option.saveflag = 0;  
end
if ~isfield(option,'savefinal')
    option.savefinal = 0;  
end
if ~isfield(option,'printflag')
    option.printflag = 0;   
end
if ~isfield(option,'vtkflag')
    option.printflag = 0;   
end
if ~isfield(option,'energyflag')
    option.energyflag = 0;   
end
if 1 == option.energyflag
    figname_mass = [pde.name,'_dt_',num2str(time.dt),'_mass.txt'];
    figname_energy = [pde.name,'_dt_',num2str(time.dt),'_energy.txt'];      
    out1 = fopen(figname_mass,'a');
    out2 = fopen(figname_energy,'a');
end

% tol = option.tol;
% tolit = option.tolit;
% maxit = option.maxit;

%%
T  = time.T;
t  = time.t0;
dt = time.dt;
tsave = time.tsave;

dir_fig  = [pde.name '/fig'];
dir_data = [pde.name '/data'];

epsilon = pde.epsilon;
gamma_a = pde.gamma_a;
gamma_b = pde.gamma_b;
C_ab    = pde.C_ab;
C_ba    = pde.C_ba;
C0      = pde.C0;
C1      = pde.C1;
% beta_m  = pde.beta_m;
% lambda  = pde.lambda;
% nu   = pde.nu;
M    = pde.M;
% e1   = pde.e1;
% e2   = pde.e2;
S1   = pde.S1;
S2   = pde.S2;
S3   = pde.S3;

Lx = domain.xright - domain.xleft;
Ly = domain.yright - domain.yleft;
Lz = domain.zright - domain.zleft;
hx = Lx/Nx;
hy = Ly/Ny;
hz = Lz/Nz;
% x  = domain.left   + hx*(1:Nx);
% y  = domain.bottom + hy*(1:Ny);
x  = domain.xleft + hx*(0:Nx-1);
y  = domain.yleft + hy*(0:Ny-1);
z  = domain.zleft + hz*(0:Nz-1);

[k_x,k_y,k_z,kx,ky,kz,kxx,kyy,kzz,k2,k4] = prepare_fft3_v2(Lx,Ly,Lz,Nx,Ny,Nz);

[xx,yy,zz] = ndgrid(x,y,z);
phi_a0 = pde.initphi_a(xx,yy,zz);
phi_b0 = pde.initphi_b(xx,yy,zz);
nfigure = 1;

beta_a = Area(phi_a0);
beta_b = Area(phi_b0);

nplot = round((T-t)/dt);
nsave = round(tsave/dt);

tstart = tic;

U0  = fun_U_init(phi_a0,phi_b0);
V0  = fun_V_init(phi_a0,phi_b0);

time1 = time; time1.T = dt;
% option.savefinal = 0;
[phi_a1, phi_b1, U1, V1] = multi_2_CAC_Vesicle_3D_First_order_MSAV(pde,domain,Nx,Ny,Nz,time1,option);
% option.savefinal = 1;

t = t+dt;

for nt = 2:nplot
    t = t+dt; 

    phi_a_star = 2*phi_a1 - phi_a0;
    phi_b_star = 2*phi_b1 - phi_b0;
    
    % Stage 1
    [H_a,H_b] = fun_H(phi_a_star,phi_b_star);
    [G_a,G_b] = fun_G(phi_a_star,phi_b_star);
    ga_1 = get_rhs1(phi_a1,phi_a0,gamma_a);
    ga_2 = get_rhs2(H_a);
    ga_3 = get_rhs2(G_a);
    gb_1 = get_rhs1(phi_b1,phi_b0,gamma_b);
    gb_2 = get_rhs2(H_b);
    gb_3 = get_rhs2(G_b);
    if isfield(pde,'rhs1_a') && isfield(pde,'exactphi_a')
        tmp1_a = pde.rhs1_a(xx,yy,zz,t,beta_a);
        tmp1_b = pde.rhs1_b(xx,yy,zz,t,beta_b);
        ga_1 = ga_1 + tmp1_a/gamma_a;
        gb_1 = gb_1 + tmp1_b/gamma_b;
    end

    phi_a1_new = inv_A(ga_1,gamma_a);
    phi_a2_new = inv_A(ga_2,gamma_a);
    phi_a3_new = inv_A(ga_3,gamma_a);

    phi_b1_new = inv_A(gb_1,gamma_b);
    phi_b2_new = inv_A(gb_2,gamma_b);
    phi_b3_new = inv_A(gb_3,gamma_b);
 
    b1 = (4*U1-U0)/3 + 1/2.*(fun_inner(1,H_a.*(phi_a1_new-(4*phi_a1-phi_a0)/3) + H_b.*(phi_b1_new-(4*phi_b1-phi_b0)/3))); 
    b2 = (4*V1-V0)/3 + 1/2.*(fun_inner(1,G_a.*(phi_a1_new-(4*phi_a1-phi_a0)/3) + G_b.*(phi_b1_new-(4*phi_b1-phi_b0)/3))); 
  
    % Stage 2s
    t11 = 1 - 1/2*(fun_inner(1,H_a.*phi_a2_new + H_b.*phi_b2_new));
    t12 =   - 1/2*(fun_inner(1,H_a.*phi_a3_new + H_b.*phi_b3_new));
    t21 =   - 1/2*(fun_inner(1,G_a.*phi_a2_new + G_b.*phi_b2_new));
    t22 = 1 - 1/2*(fun_inner(1,G_a.*phi_a3_new + G_b.*phi_b3_new));

    T_matrix = [t11 t12; t21 t22]; b_vector = [b1; b2];
    
    UV = T_matrix \ b_vector;
    
    U = UV(1);
    V = UV(2);

    % Stage 3
    phi_a = phi_a1_new + U*phi_a2_new + V*phi_a3_new;
    phi_b = phi_b1_new + U*phi_b2_new + V*phi_b3_new;

    %% update phi0
    phi_a0 = phi_a1; phi_a1 = phi_a;  
    phi_b0 = phi_b1; phi_b1 = phi_b; 
    U0 = U1; U1 = U; 
    V0 = V1; V1 = V; 

    if 1 == option.energyflag
        calculate_energy1(out1,out2,hx,hy,hz,t,phi_a0,phi_a1,phi_a,phi_b0,phi_b1,phi_b,U1,U0,V1,V0);
    end

    if  0 == mod(nt,nsave)
        if 1 == option.printflag
            timeElapsed = toc(tstart);
            fprintf('epsilon=%.3f,t=%.4f/%.3f, dt=%.2e, Nx=%d, Ny=%d, Nz=%d, timeElapsed=%f\n',epsilon,t,T,dt,Nx,Ny,Nz,timeElapsed);
        end
        
        if 1 == option.saveflag
            ss_a = [dir_data '/phi_a_t=' num2str(t) '.txt'];
            ss_b = [dir_data '/phi_b_t=' num2str(t) '.txt'];
            fid_a = fopen(ss_a, 'wt'); 
            fid_b = fopen(ss_b, 'wt');
            fprintf(fid_a, '%f\n', phi_a(:));
            fprintf(fid_b, '%f\n', phi_b(:));
            fclose(fid_a);
            fclose(fid_b);
        end
        
        nfigure = nfigure +1;
        if 1 == option.plotflag
            if 1 == option.vtkflag
                write_vtk_grid_values(dir_data,x,y,z,nt,phi0);
            end
            if 1 == option.saveflag
                showsolution_3D(nfigure,xx,yy,zz,phi_a-phi_b,t,dir_fig);
            else
%                 subplot(1,2,1);
%                 phiphi = pde.exactphi(xx,yy,t);
                showsolution_3D(nfigure,xx,yy,zz,phi_a-phi_b,t);
%                 subplot(1,2,2);
%                 showsolution_2D(nfigure,xx,yy,pde.exact(xx,yy,t),t);
            end
        end
    end
    
end

if 1 == option.savefinal
    name=['phi_e',num2str(pde.epsilon),'gamma_a',num2str(pde.gamma_a),...
          'M',num2str(pde.M),'Nx=',num2str(Nx),'Ny=',num2str(Ny),'Nz=',num2str(Nz),...
          'dt=',num2str(dt),'T=',num2str(T)];    
    filename=[name '.mat'];
    save(filename,'epsilon','xx','yy','zz','hx','hy','hz','Nx','Ny','Nz','dt','T',...
         'phi_a','phi_b','domain');
end

if 1 == option.energyflag
    fclose(out1);
    fclose(out2);
end
end

function result = fun_U_init(phi_a,phi_b)
global C0
E1 = fun_inner(1,W(phi_a,phi_b));
if E1 + C0 <0
    disp("Root < 0");
    return;
end
result  = sqrt(E1 + C0);
end

function result = fun_V_init(phi_a,phi_b)
global beta_a beta_b M C1
Area_potential = M./2.*(Area(phi_a) - beta_a).^2 ...
                +M./2.*(Area(phi_b) - beta_b).^2;
if Area_potential + C1 <0
    disp("Root < 0");
    return;
end
result  = sqrt(Area_potential + C1);
end

function result = W(phi_a,phi_b)
global C_ab
result = Wi_fun(phi_a) + Wi_fun(phi_b) - C_ab./2.*(phi_a.^2-1).*(phi_b.^2-1);
end

function result = Wi_fun(phi)
global epsilon
result = 6./epsilon.^2.*phi.^2.*grad_square(phi) ...
         - 2/epsilon.^2.*grad_square(phi) ...
         + 1/epsilon.^4.*(f(phi)).^2;
result = result.*epsilon/2;
end

function result = wi_tilde_fun(phi)
global epsilon
    div_term = diff_x(phi.^2.*diff_x(phi)) + diff_y(phi.^2.*diff_y(phi)) + diff_z(phi.^2.*diff_z(phi));
    result = 6./epsilon.*(phi.*grad_square(phi) - div_term) ...
             + 2/epsilon.*lap_diff(phi) ...
             + 1/epsilon.^3.*f(phi).*f_der(phi);
end

function [H_a,H_b] = fun_H(phi_a,phi_b)
global C_ab C_ba C0
E1 = fun_inner(1,W(phi_a,phi_b));
if E1 + C0 < 0 
    disp("Root < 0");
    return;
end
omega_a_tilde = wi_tilde_fun(phi_a) - C_ab*phi_a.*(phi_b.^2-1);
omega_b_tilde = wi_tilde_fun(phi_b) - C_ba*phi_b.*(phi_a.^2-1);
H_a = omega_a_tilde./sqrt(E1 + C0);
H_b = omega_b_tilde./sqrt(E1 + C0);
end

function [G_a,G_b] = fun_G(phi_a,phi_b)
global beta_a beta_b C1 M
Area_potential = M./2.*(Area(phi_a) - beta_a).^2 ...
                +M./2.*(Area(phi_b) - beta_b).^2;
if Area_potential + C1 < 0 
    disp("Root < 0");
    return;
end
omega_a_tilde = M.*(Area(phi_a) - beta_a).*omega(phi_a);
omega_b_tilde = M.*(Area(phi_b) - beta_b).*omega(phi_b);
G_a = omega_a_tilde./sqrt(Area_potential + C1);
G_b = omega_b_tilde./sqrt(Area_potential + C1);
end

function result = get_rhs1(phi1,phi0,gamma)
global dt epsilon S1 S2 S3
phi_star = 2*phi1 - phi0;
result = (4*phi1-phi0)/(2*dt)/gamma ...
         + S1/epsilon.^3.*phi_star - S2/epsilon*lap_diff(phi_star) ...
         + S3*epsilon*lap_diff(lap_diff(phi_star));
end

function result = get_rhs2(H)
global Lx Ly Lz
Hb  = H - fun_inner(1,H)/(Lx*Ly*Lz);
result = -Hb;
end

function result = inv_A(phi,gamma)
global dt k2 epsilon S1 S2 S3
    L1 = epsilon.*k2.^2;
    L2 = S1/epsilon.^3 - S2/epsilon*k2 + S3*epsilon*k2.^2;
    phihat = fftn(phi);
    r      = phihat./(3./(2*dt)./gamma + L1 + L2);
    result = real(ifftn(r));
end

function [] = calculate_energy1(out1,out2,hx,hy,hz,t,phi_a0,phi_a1,phi_a,phi_b0,phi_b1,phi_b,U1,U0,V1,V0)
global M epsilon beta_a beta_b S1 S2 S3 C0 C1

phi_a_star = 2*phi_a1-phi_a0;
phi_b_star = 2*phi_b1-phi_b0;
U_star = 2*U1-U0;
V_star = 2*V1-V0;

Area_potential = M./2*(Area(phi_a) - beta_a).^2 ...
                + M./2*(Area(phi_b) - beta_b).^2 ;

energy_part1 = fun_inner(1,1./4.*epsilon.*lap_diff(phi_a).^2 + 1./4.*epsilon.*lap_diff(phi_b).^2) ;
energy_part2 = fun_inner(1,W(phi_a,phi_b));

energy_bdf_part1 = fun_inner(1,1./4.*epsilon.*(lap_diff(phi_a).^2+lap_diff(phi_a_star).^2) + 1./4.*epsilon.*(lap_diff(phi_b).^2+lap_diff(phi_b_star).^2));


energy_S = S1./2./epsilon.^3.*(phi_a1 - phi_a0).^2 ...
         + S2./2./epsilon.*lap_diff(phi_a1 - phi_a0).^2 ...
         + S3.*epsilon./2.*lap_diff(lap_diff(phi_a1 - phi_a0).^2) ...
         + S1./2./epsilon.^3.*(phi_b1 - phi_b0).^2 ...
         + S2./2./epsilon.*lap_diff(phi_b1 - phi_b0).^2 ...
         + S3.*epsilon./2.*lap_diff(lap_diff(phi_b1 - phi_b0).^2);
energy_S = fun_inner(1,energy_S);

energy_original = energy_part1 + energy_part2 + Area_potential;

energy_modified = energy_bdf_part1 + energy_S + (U1.^2+U_star.^2)/4 - C0 + (V1.^2+V_star.^2)/4 - C1;

mass_a = fun_inner(1,phi_a);
mass_b = fun_inner(1,phi_b);
mass   = mass_a + mass_b;

surface_a = Area(phi_a);
surface_b = Area(phi_b);
surface   = surface_a + surface_b;

fprintf(out1,'%14.6e  %.8f  %.8f\n',t,mass,surface);
fprintf(out2,'%14.6e  %f  %f\n',t,energy_original,energy_modified);
end

function lap=lap_diff(phi)
global k2
    lap=real(ifftn((k2.*fftn(phi))));
end

function lap=diff_x(phi)
global kx
    lap=real(ifftn((kx.*fftn(phi))));
end

function lap=diff_y(phi)
global ky
    lap=real(ifftn((ky.*fftn(phi))));
end

function lap=diff_z(phi)
global kz
    lap=real(ifftn((kz.*fftn(phi))));
end

function result = grad_square(phi)
    result = diff_x(phi).^2 + diff_y(phi).^2 + diff_z(phi).^2;
end

function r = fun_inner(f,g)
global hx hy hz
    r1 = fftn(f.*g);
    r = r1(1,1,1)*hx*hy*hz;
end

function result = omega(phi)
global epsilon
    result = -epsilon.*lap_diff(phi) + 1/epsilon.*f(phi);
end

function result = f_der(phi)
    result = 3.*phi.^2-1;
end

function result = f(phi)
    result = phi.^3 - phi;
end

function result = F(phi)
    result = 1/4*(phi.^2-1).^2;
end

function result = Area(phi)
global epsilon
    result = fun_inner(1,epsilon./2.*grad_square(phi)+1/epsilon.*F(phi));
end
