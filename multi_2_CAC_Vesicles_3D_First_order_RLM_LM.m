function [phi_a,phi_b,eta,xi_a,xi_b] = multi_2_CAC_Vesicles_3D_First_order_RLM_LM(pde,domain,Nx,Ny,Nz,time,option)
% Solve 2D Vesicle model CSAV_LM
% Jingjing Song
% 11/21/2025
global dt kx ky kz kxx kyy kzz k2 k4 hx hy hz Lx Ly Lz ...
       C_ab C_ba ...
       epsilon M_a M_b S1 S2 S3 C0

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
    figname_mass = [pde.name,'_S1_',num2str(pde.S1),'_dt_',num2str(time.dt),'_mass.txt'];
    figname_energy = [pde.name,'_S1_',num2str(pde.S1),'_dt_',num2str(time.dt),'_energy.txt'];     
    out1 = fopen(figname_mass,'w');
    out2 = fopen(figname_energy,'w');
end

%% options for fsolve
opts = optimoptions('fsolve','Display','off',...
                       'StepTolerance', option.tol, ...
                       'FunctionTolerance',option.tolit,...
                       'MaxIterations',option.maxit);

%%
T  = time.T;
t  = time.t0;
dt = time.dt;
tsave = time.tsave;

dir_fig  = [pde.name '/fig'];
dir_data = [pde.name '/data'];

epsilon = pde.epsilon;
M_a       = pde.M_a;
M_b       = pde.M_b;
S1      = pde.S1;
S2      = pde.S2;
S3      = pde.S3;
C0      = pde.C0;
C_ab    = pde.C_ab;
C_ba    = pde.C_ba;
alpha   = pde.alpha;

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
% k_x = 1i*[0:Nx/2 -Nx/2+1:-1]*(2*pi/Lx);
% k_y = 1i*[0:Ny/2 -Ny/2+1:-1]*(2*pi/Ly);
% [kx, ky] = ndgrid(k_x,k_y);
% 
% k2x = k_x.^2;
% k2y = k_y.^2;
% [kxx, kyy] = ndgrid(k2x,k2y);
% k2 = kxx + kyy;
% k4 = k2.^2;

[xx,yy,zz] = ndgrid(x,y,z);
phi_a0 = pde.init_a(xx,yy,zz);
phi_b0 = pde.init_b(xx,yy,zz);
phi_a00 = phi_a0;
phi_b00 = phi_b0;
nfigure =1;

%% plot initial value
nfigure =1;
if 1 == option.saveflag
    if ~exist(dir_data,'dir')
        mkdir(dir_data);
    end
    ss1_a = [dir_data '/phi_a_t=' num2str(t) '.txt'];
    ss1_b = [dir_data '/phi_b_t=' num2str(t) '.txt'];
    writematrix(phi_a0,ss1_a,'Delimiter',' ');
    writematrix(phi_b0,ss1_b,'Delimiter',' ');
    writematrix(xx,[dir_data '/X.txt'],'Delimiter',' ');
    writematrix(yy,[dir_data '/Y.txt'],'Delimiter',' ');
    writematrix(zz,[dir_data '/Z.txt'],'Delimiter',' ');
end
if 1 == option.plotflag
    if 1 == option.saveflag
        showsolution_3D(nfigure,xx,yy,zz,phi_a0-phi_b0,t,dir_fig);
    else
        showsolution_3D(nfigure,xx,yy,zz,phi_a0-phi_b0,t);
    end
end


nplot = round((T-t)/dt);
nsave = round(tsave/dt);

tstart = tic;

% Initial energy
if 1 == option.energyflag
    calculate_energy(out1,out2,t,phi_a0,phi_b0);
end

eta0 = 1;

for nt = 1:nplot
    t = t+dt;
     
    phi_a_star = phi_a0;
    phi_b_star = phi_b0;
    
    % step 1
    g_a1 = phi_a0/dt/M_a...
           + S1./epsilon.^3.*(phi_a_star - 1./(Lx.*Ly.*Lz).*fun_inner(phi_a_star,1)) ...
           - S2./epsilon.*(lap_diff(phi_a_star) - 1./(Lx.*Ly.*Lz).*fun_inner(lap_diff(phi_a_star),1)) ...
           + S3*epsilon.*(lap_diff(lap_diff(phi_a_star)) - 1./(Lx.*Ly.*Lz).*fun_inner(lap_diff(lap_diff(phi_a_star)),1));
    g_b1 = phi_b0/dt/M_b...
           + S1./epsilon.^3.*(phi_b_star - 1./(Lx.*Ly.*Lz).*fun_inner(phi_b_star,1)) ...
           - S2./epsilon.*(lap_diff(phi_b_star) - 1./(Lx.*Ly.*Lz).*fun_inner(lap_diff(phi_b_star),1)) ...
           + S3*epsilon.*(lap_diff(lap_diff(phi_b_star)) - 1./(Lx.*Ly.*Lz).*fun_inner(lap_diff(lap_diff(phi_b_star)),1));
    if isfield(pde,'rhs1_a') && isfield(pde,'exactphi_a')
%         ephi   = pde.exact(xx,yy,t);
%         ephi_t = pde.exact_t(xx,yy,t);
%         emu   = epsilon*lap_diff(lap_diff(ephi)) + delta_Q(ephi);
%         tmp  = ephi_t./M - lap_diff(emu);
        tmp_a = pde.rhs_a(xx,yy,zz,t);
        tmp_b = pde.rhs_b(xx,yy,zz,t);
        g_a1 = g_a1 + tmp_a/M_a;
        g_b1 = g_b1 + tmp_b/M_b;
    end
    g_a2 = -eta0.*(delta_Qi(phi_a_star)-fun_inner(1,delta_Qi(phi_a_star))./(Lx*Ly*Lz)...
        - C_ab*phi_a_star.*(phi_b_star.^2-1) - fun_inner(1,- C_ab*phi_a_star.*(phi_b_star.^2-1))./(Lx*Ly*Lz));
    g_b2 = -eta0.*(delta_Qi(phi_b_star)-fun_inner(1,delta_Qi(phi_b_star))./(Lx*Ly*Lz)...
        - C_ba*phi_b_star.*(phi_a_star.^2-1) - fun_inner(1,- C_ba*phi_b_star.*(phi_a_star.^2-1))./(Lx*Ly*Lz));
    g_a3 =   delta_B(phi_a_star)-fun_inner(1,delta_B(phi_a_star))./(Lx*Ly*Lz);
    g_b3 =   delta_B(phi_b_star)-fun_inner(1,delta_B(phi_b_star))./(Lx*Ly*Lz);

    phi_a1_new = inv_A(g_a1,M_a);
    phi_b1_new = inv_A(g_b1,M_b);
    phi_a2_new = inv_A(g_a2,M_a);
    phi_b2_new = inv_A(g_b2,M_b);
    phi_a3_new = inv_A(g_a3,M_a);
    phi_b3_new = inv_A(g_b3,M_b);

    % Step 3
    xi_a = fun_inner(delta_B(phi_a_star),phi_a0-phi_a1_new-phi_a2_new) ./ fun_inner(delta_B(phi_a_star),phi_a3_new);

    xi_a = fsolve(@(xi_a)non_fun_xi(xi_a,phi_a1_new,phi_a2_new,phi_a3_new,phi_a00),xi_a,...
                   opts);

    xi_b = fun_inner(delta_B(phi_b_star),phi_b0-phi_b1_new-phi_b2_new) ./ fun_inner(delta_B(phi_b_star),phi_b3_new);

    xi_b = fsolve(@(xi_b)non_fun_xi(xi_b,phi_b1_new,phi_b2_new,phi_b3_new,phi_b00),xi_b,...
                   opts);

%     eta_initial = 1; 
%     eta = fsolve(@(eta)non_fun_eta(eta,xi,phi1_new,phi2_new,phi3_new,phi0),eta_initial,...
%                    opts);
    
    % Step 4
    phi_a = phi_a1_new + phi_a2_new + xi_a*phi_a3_new;
    phi_b = phi_b1_new + phi_b2_new + xi_b*phi_b3_new;
    eta = fun_eta(eta0,alpha,xi_a,xi_b,phi_a,phi_a0,phi_b,phi_b0);
    
    %% update phi0
    phi_a0 = phi_a;
    phi_b0 = phi_b;
    eta0 = eta;
    
    if 1 == option.energyflag
        calculate_energy(out1,out2,t,phi_a,phi_b);
    end

    if  0 == mod(nt,nsave)
        if 1 == option.printflag
            timeElapsed = toc(tstart);
            fprintf('xi_a=%.4e,xi_b=%.4e,eta=%.4e,epsilon=%.3f,t=%.5f/%.4f, dt=%.2e, Nx=%d, Ny=%d, Nz=%d, timeElapsed=%f\n',xi_a,xi_b,eta,epsilon,t,T,dt,Nx,Ny,Nz,timeElapsed);
        end
        
        if 1 == option.saveflag
            if ~exist(dir_data,'dir')
                mkdir(dir_data);
            end
            ss1_a = [dir_data '/phi_a_t=' num2str(t) '.txt'];
            ss1_b = [dir_data '/phi_b_t=' num2str(t) '.txt'];
            writematrix(phi_a,ss1_a,'Delimiter',' ');
            writematrix(phi_b,ss1_b,'Delimiter',' ');
        end
        
        nfigure = nfigure +1;
        if 1 == option.plotflag
            if 1 == option.vtkflag
                write_vtk_grid_values(dir_data,x,y,z,nt,phi0);
            end
            if 1 == option.saveflag
                showsolution_3D(nfigure,xx,yy,zz,phi_a-phi_b,t,dir_fig);
            else
                showsolution_3D(nfigure,xx,yy,zz,phi_a-phi_b,t);
            end
        end
    end
    
end

if 1 == option.savefinal
    name=['phi_e',num2str(pde.epsilon),'M_a',num2str(pde.M_a),'S1=',num2str(pde.S1),...
          'Nx=',num2str(Nx),'Ny=',num2str(Ny),'Nz=',num2str(Nz),'dt=',num2str(dt)];    
    filename=[name '.mat'];
    save(filename,'epsilon','xx','yy','zz','hx','hy','hz','Nx','Ny','Nz','dt','T','phi_a','phi_b','domain');
end

if 1 == option.energyflag
    fclose(out1);
    fclose(out2);
end
end

function result = inv_A(phi,M)
global dt k2 S1 S2 S3 epsilon
    L1 = epsilon.*k2.^2;
    L2 = S1/epsilon.^3 - S2/epsilon*k2 + S3*epsilon.*k2.^2;
    phihat = fftn(phi);
    r      = phihat./(1/dt/M + L1 + L2);
    r(1,1,1) = phihat(1,1,1)./(1/dt/M + L1(1,1,1) - L1(1,1,1) + L2(1,1,1) - L2(1,1,1));
    result = real(ifftn(r));
end

% function result = fun_Q(phi_a, phi_b)
%     result = fun_Qi(phi_a) + fun_Qi(phi_b);
% end

function result = fun_Qi(phi)
global epsilon
    result = 6./epsilon.^2.*phi.^2.*grad_square(phi) ...
             - 2/epsilon.^2.*grad_square(phi) ...
             + 1/epsilon.^4.*(f(phi)).^2;
    result = result*epsilon/2;
end

function result = delta_Qi(phi)
global epsilon
    div_term = diff_x(phi.^2.*diff_x(phi)) + diff_y(phi.^2.*diff_y(phi)) + diff_z(phi.^2.*diff_z(phi));
    result = 6./epsilon.*(phi.*grad_square(phi) - div_term) ...
             + 2/epsilon.*lap_diff(phi) ...
             + 1/epsilon.^3.*f(phi).*f_der(phi);
end

function r = fun_inner(f,g)
global hx hy hz
    r1 = fftn(f.*g);
    r = r1(1,1,1)*hx*hy*hz;
end

function [] = calculate_energy(out1,out2,t,phi_a,phi_b)
global epsilon C_ab
energy_linear = fun_inner(1,1./2.*epsilon.*lap_diff(phi_a).^2 + 1./2.*epsilon.*lap_diff(phi_b).^2);
energy_nonlinear = fun_inner(1,fun_Qi(phi_a) + fun_Qi(phi_b) - C_ab./2.*(phi_a.^2-1).*(phi_b.^2-1));

energy_original = energy_linear + energy_nonlinear;
energy_original_discrete = energy_original;

mass_a    = fun_inner(1,phi_a);
mass_b    = fun_inner(1,phi_b);
surface_a = B(phi_a);
surface_b = B(phi_b);

mass      = mass_a + mass_b;
surface   = surface_a + surface_b;

fprintf(out1,'%14.6e  %.10f %.10f \n',t,mass,surface);
fprintf(out2,'%14.6e  %f  %f\n',t,energy_original,energy_original_discrete);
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

function result = f_der(phi)
    result = 3.*phi.^2-1;
end

function result = f(phi)
    result = phi.^3 - phi;
end

function result = F(phi)
    result = 1/4*(phi.^2-1).^2;
end

function result = B(phi)
global hx hy hz epsilon
    r = fftn(epsilon./2.*grad_square(phi)+1/epsilon.*F(phi));
    result = r(1,1,1)*hx*hy*hz;
end

function result = delta_B(phi)
global epsilon
    result = -epsilon*lap_diff(phi) + 1/epsilon.*f(phi);
end

function r = non_fun_xi(xi,phi_new1,phi_new2,phi_new3,phi0)
    left = B(phi_new1+phi_new2+xi.*phi_new3);
    right = B(phi0);
    r = left - right;
end

function r = fun_eta(eta0,alpha,xi_a,xi_b,phi_a,phi_a0,phi_b,phi_b0)
global C_ab C_ba
    left = fun_inner(1,fun_Qi(phi_a)+fun_Qi(phi_b)-(fun_Qi(phi_a0)+fun_Qi(phi_b0)))...
           + fun_inner(1, - C_ab./2.*(phi_a.^2-1).*(phi_b.^2-1) - (- C_ab./2.*(phi_a0.^2-1).*(phi_b0.^2-1)));
    right = eta0.*(fun_inner(delta_Qi(phi_a0),phi_a-phi_a0) - fun_inner(C_ab*phi_a0.*(phi_b0.^2-1),phi_a-phi_a0))...
           + eta0.*(fun_inner(delta_Qi(phi_b0),phi_b-phi_b0) - fun_inner(C_ba*phi_b0.*(phi_a0.^2-1),phi_b-phi_b0))... 
           - xi_a.*fun_inner(delta_B(phi_a0),phi_a-phi_a0) - xi_b.*fun_inner(delta_B(phi_b0),phi_b-phi_b0);
    r = eta0 + alpha * (-left + right);
end


