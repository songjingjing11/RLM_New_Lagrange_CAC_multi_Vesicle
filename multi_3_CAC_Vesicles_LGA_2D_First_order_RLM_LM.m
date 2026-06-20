function [phi_a, phi_b, phi_c, eta, xi_a, xi_b, xi_c, weigx, weigy, Lx, Ly, X, Y] = multi_3_CAC_Vesicles_LGA_2D_First_order_RLM_LM(pde,domain,nx,ny,time,option)
% Solve 2D multi Vesicle model LGA_CSAV_LM
% Jingjing Song
% 12/18/2025

addpath('../../JieShen_code/Legendre/','-begin');

global dt Lx Ly epsilon M_a M_b M_c C0 S1 S2 S3 C_ab C_ba C_ac C_ca C_bc C_cb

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
    out1 = fopen(figname_mass,'w');
    out2 = fopen(figname_energy,'w');
end

% save_xi
if 1 == option.saveflag || 1 == option.energyflag
    figname_xi_eta = [pde.name,'_dt_',num2str(time.dt),'_xi_eta.txt'];
    out_xi_eta = fopen(figname_xi_eta,'w');
end

%% options for fsolve
opts = optimoptions('fsolve','Display','off',...
                       'StepTolerance', option.tol, ...
                       'FunctionTolerance',option.tolit,...
                       'MaxIterations',option.maxit);

%%
tol = option.tol;
tolit = option.tolit;
maxit = option.maxit;

%%
T  = time.T;
t  = time.t0;
dt = time.dt;
tsave = time.tsave;

dir_fig  = [pde.name '/fig'];
dir_data = [pde.name '/data'];

epsilon = pde.epsilon;
M_a = pde.M_a;
M_b = pde.M_b;
M_c = pde.M_c;
C0 = pde.C0;
C_ab    = pde.C_ab;
C_ba    = pde.C_ba;
C_ac    = pde.C_ac;
C_ca    = pde.C_ca;
C_bc    = pde.C_bc;
C_cb    = pde.C_cb;
S1 = pde.S1;
S2 = pde.S2;
S3 = pde.S3;
alpha   = pde.alpha;

% Lx1 = domain.right - domain.left;
% Ly1 = domain.top   - domain.bottom;
Lx = (domain.right - domain.left)/2;
wx = @(x) Lx*x + (domain.right + domain.left)/2;
Ly = (domain.top   - domain.bottom)/2;
wy = @(y) Ly*y + (domain.top + domain.bottom)/2;

% Neumann
bkx = - ((0:nx-2)./(2:nx)).*((1:nx-1)./(3:nx+1)); % Page 146
bky = - ((0:ny-2)./(2:ny)).*((1:ny-1)./(3:ny+1)); % Page 146

% basis function satisfies the zero Dirichlet boundary conditions
% Kpx = nx + 31;
Kpx = 2*nx - 1;
[nodex, weigx] = legslb(Kpx);
weigdx = spdiags(weigx, 0, Kpx, Kpx);

% Kpy = ny + 31;
Kpy = 2*ny - 1;
[nodey, weigy] = legslb(Kpy);
weigdy = spdiags(weigy, 0, Kpy, Kpy);

[X, Y] = ndgrid(wx(nodex), wy(nodey));
[d2basx, dbasx, basx] = lepolym123(nx, nodex);
[d2basy, dbasy, basy] = lepolym123(ny, nodey);

if nx + 1 == size(basx,1) && Kpx == size(basx,2)
    d2basx = d2basx.';
    dbasx = dbasx.';
    basx = basx.';
%     fprintf("transpose x\n");
end

if ny + 1 == size(basy,1) && Kpy == size(basy,2)
    d2basy = d2basy.';
    dbasy = dbasy.';
    basy = basy.';
%     fprintf("transpose y\n");
end

phix  = basx(:, 1:nx-1)  + basx(:, 3:nx+1) * spdiags(bkx', 0, nx-1, nx-1); % [nx-1, nx+2]
dphix = dbasx(:, 1:nx-1) + dbasx(:, 3:nx+1) * spdiags(bkx', 0, nx-1, nx-1);
d2phix = d2basx(:, 1:nx-1) + d2basx(:, 3:nx+1) * spdiags(bkx', 0, nx-1, nx-1);
phiy  = basy(:, 1:ny-1)  + basy(:, 3:ny+1) * spdiags(bky', 0, ny-1, ny-1); % [ny-1, ny+2]
dphiy = dbasy(:, 1:ny-1) + dbasy(:, 3:ny+1) * spdiags(bky', 0, ny-1, ny-1);
d2phiy = d2basy(:, 1:ny-1) + d2basy(:, 3:ny+1) * spdiags(bky', 0, ny-1, ny-1);

% mass matrix and stiffness matrix
Massx = phix.' * weigdx * phix; % mass matrix
Sx = dphix.' * weigdx * dphix; % stiffness matrix
[Vx, DMx] = eig(Sx, Massx, 'chol');  %(S*V = M*V*D or inv(M)*S*V = V*D)
err = norm(Sx*Vx - Massx*Vx*DMx);
Dx = diag(DMx);

% mass matrix and stiffness matrix
Massy = phiy.' * weigdy * phiy; % mass matrix
Sy = dphiy.' * weigdy * dphiy; % stiffness matrix
[Vy, DMy] = eig(Sy, Massy, 'chol');  %(S*V = M*V*D or inv(M)*S*V = V*D)
err = norm(Sy*Vy - Massy*Vy*DMy);
Dy = diag(DMy);

phi_a0 = pde.initphi_a(X,Y);
phi_b0 = pde.initphi_b(X,Y);
phi_c0 = pde.initphi_c(X,Y);

phi_a00 = phi_a0;
phi_b00 = phi_b0;
phi_c00 = phi_c0;

F_a0_hat = phix.' * weigdx * phi_a0 * weigdy * phiy;
phi_a0_hat = Massx \ F_a0_hat / Massy.';

F_b0_hat = phix.' * weigdx * phi_b0 * weigdy * phiy;
phi_b0_hat = Massx \ F_b0_hat / Massy.';

F_c0_hat = phix.' * weigdx * phi_c0 * weigdy * phiy;
phi_c0_hat = Massx \ F_c0_hat / Massy.';

F_a00_hat = phix.' * weigdx * phi_a00 * weigdy * phiy;
phi_a00_hat = Massx \ F_a00_hat / Massy.';

F_b00_hat = phix.' * weigdx * phi_b00 * weigdy * phiy;
phi_b00_hat = Massx \ F_b00_hat / Massy.';

F_c00_hat = phix.' * weigdx * phi_c00 * weigdy * phiy;
phi_c00_hat = Massx \ F_c00_hat / Massy.';

nfigure = 1;
%% plot initial value
if 1 == option.saveflag
    if ~exist(dir_data,'dir')
        mkdir(dir_data);
    end
    ss_a = [dir_data '/phi_a_t=' num2str(t) '.txt'];
    ss_b = [dir_data '/phi_b_t=' num2str(t) '.txt'];
    ss_c = [dir_data '/phi_c_t=' num2str(t) '.txt'];
    fid_a = fopen(ss_a, 'wt');
    fid_b = fopen(ss_b, 'wt');
    fid_c = fopen(ss_c, 'wt');
    fprintf(fid_a, '%f\n', phi_a0(:));
    fprintf(fid_b, '%f\n', phi_b0(:));
    fprintf(fid_c, '%f\n', phi_c0(:));
    fclose(fid_a);
    fclose(fid_b);
    fclose(fid_c);
end
if 1 == option.plotflag
    if 1 == option.saveflag
        showsolution_2D(nfigure,xx,yy,phi_a0-phi_b0-phi_c0,t,dir_fig);
    else
        showsolution_2D(nfigure,xx,yy,phi_a0-phi_b0-phi_c0,t);
    end
end

nplot = round((T-t)/dt);
nsave = round(tsave/dt);

tstart = tic;

eta0 = 1;

%% Initial energy  
if 1 == option.energyflag
    calculate_energy1(out1,out2,t,phi_a0, phi_a0_hat,phi_b0, phi_b0_hat,phi_c0, phi_c0_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigx, weigy);
end

for nt = 1:nplot
    t = t + dt;
    
    phi_a_star = phi_a0;
    phi_b_star = phi_b0;
    phi_c_star = phi_c0;

    Fa_hat = phix.' * weigdx * phi_a_star * weigdy * phiy;
    phi_a_star_hat = Massx \ Fa_hat / Massy.';

    Fb_hat = phix.' * weigdx * phi_b_star * weigdy * phiy;
    phi_b_star_hat = Massx \ Fb_hat / Massy.';

    Fc_hat = phix.' * weigdx * phi_c_star * weigdy * phiy;
    phi_c_star_hat = Massx \ Fc_hat / Massy.';

    [k_a, k_b, k_c] = fun_k(phi_a_star,phi_a_star_hat, phi_b_star, phi_b_star_hat, phi_c_star, phi_c_star_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigdx, weigdy, Massx, Massy);
    k_abar = fun_bar(k_a, weigx, weigy, Lx, Ly);
    k_bbar = fun_bar(k_b, weigx, weigy, Lx, Ly);
    k_cbar = fun_bar(k_c, weigx, weigy, Lx, Ly);

    delta_Area_a = omega(phi_a_star, phi_a_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy);
    delta_Area_abar = fun_bar(delta_Area_a, weigx, weigy, Lx, Ly);

    delta_Area_b = omega(phi_b_star, phi_b_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy);
    delta_Area_bbar = fun_bar(delta_Area_b, weigx, weigy, Lx, Ly);

    delta_Area_c = omega(phi_c_star, phi_c_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy);
    delta_Area_cbar = fun_bar(delta_Area_c, weigx, weigy, Lx, Ly);

    sub1rhs_a = phi_a0 / (dt * M_a);
    sub1rhs_b = phi_b0 / (dt * M_b);
    sub1rhs_c = phi_c0 / (dt * M_c);
    if isfield(pde,'rhsf_a') && isfield(pde,'exactphi_a')
        tmp_a = pde.rhsf_a(X,Y,t,beta_a);
        tmp_b = pde.rhsf_b(X,Y,t,beta_b);
        tmp_c = pde.rhsf_c(X,Y,t,beta_c);
        sub1rhs_a = sub1rhs_a + tmp_a/M_a;
        sub1rhs_b = sub1rhs_b + tmp_b/M_b;
        sub1rhs_c = sub1rhs_c + tmp_c/M_c;
    end

    % phi_a
    sub1rhs_a_hat = phix.' * weigdx * sub1rhs_a * weigdy * phiy;

    sub2rhs_a_hat1 = - (Sx * phi_a_star_hat * Massy.'/ (Lx^2) + Massx * phi_a_star_hat * Sy.'/(Ly^2));
    coeff_sub2rhs_a_hat1 = Massx \ sub2rhs_a_hat1 / Massy.'; 

    sub2rhs_a_hat = phix.' * weigdx * ( - eta0.*k_abar + S1./epsilon.^3.*phi_a_star) * weigdy * phiy ...
                    + S2./epsilon.*(Sx * phi_a_star_hat * Massy.'/ (Lx^2) + Massx * phi_a_star_hat * Sy.'/(Ly^2)) ...
                    - epsilon.*S3.*(Sx * coeff_sub2rhs_a_hat1 * Massy.'/ (Lx^2) + Massx * coeff_sub2rhs_a_hat1 * Sy.'/(Ly^2));

    sub3rhs_a_hat = phix.' * weigdx * (delta_Area_abar) * weigdy * phiy;


    sub1rhs_b_hat = phix.' * weigdx * sub1rhs_b * weigdy * phiy;

    % phi_b
    sub2rhs_b_hat1 = - (Sx * phi_b_star_hat * Massy.'/ (Lx^2) + Massx * phi_b_star_hat * Sy.'/(Ly^2));
    coeff_sub2rhs_b_hat1 = Massx \ sub2rhs_b_hat1 / Massy.'; 

    sub2rhs_b_hat = phix.' * weigdx * ( - eta0.*k_bbar + S1./epsilon.^3.*phi_b_star) * weigdy * phiy ...
                    + S2./epsilon.*(Sx * phi_b_star_hat * Massy.'/ (Lx^2) + Massx * phi_b_star_hat * Sy.'/(Ly^2)) ...
                    - epsilon.*S3.*(Sx * coeff_sub2rhs_b_hat1 * Massy.'/ (Lx^2) + Massx * coeff_sub2rhs_b_hat1 * Sy.'/(Ly^2));

    sub3rhs_b_hat = phix.' * weigdx * (delta_Area_bbar) * weigdy * phiy;


    % phi_c
    sub1rhs_c_hat = phix.' * weigdx * sub1rhs_c * weigdy * phiy;

    sub2rhs_c_hat1 = - (Sx * phi_c_star_hat * Massy.'/ (Lx^2) + Massx * phi_c_star_hat * Sy.'/(Ly^2));
    coeff_sub2rhs_c_hat1 = Massx \ sub2rhs_c_hat1 / Massy.'; 

    sub2rhs_c_hat = phix.' * weigdx * ( - eta0.*k_cbar + S1./epsilon.^3.*phi_c_star) * weigdy * phiy ...
                    + S2./epsilon.*(Sx * phi_c_star_hat * Massy.'/ (Lx^2) + Massx * phi_c_star_hat * Sy.'/(Ly^2)) ...
                    - epsilon.*S3.*(Sx * coeff_sub2rhs_c_hat1 * Massy.'/ (Lx^2) + Massx * coeff_sub2rhs_c_hat1 * Sy.'/(Ly^2));

    sub3rhs_c_hat = phix.' * weigdx * (delta_Area_cbar) * weigdy * phiy;

    
    %% begin ->->-> Full Diagoizatioin  It's good! 
    sub1rhs1_a_hat = (Massx*Vx) \ (sub1rhs_a_hat + sub2rhs_a_hat) / (Massy*Vy).';
    sub2rhs1_a_hat = (Massx*Vx) \ sub3rhs_a_hat / (Massy*Vy).';

    sub1rhs1_b_hat = (Massx*Vx) \ (sub1rhs_b_hat + sub2rhs_b_hat) / (Massy*Vy).';
    sub2rhs1_b_hat = (Massx*Vx) \ sub3rhs_b_hat / (Massy*Vy).';

    sub1rhs1_c_hat = (Massx*Vx) \ (sub1rhs_c_hat + sub2rhs_c_hat) / (Massy*Vy).';
    sub2rhs1_c_hat = (Massx*Vx) \ sub3rhs_c_hat / (Massy*Vy).';
  
    % Vectorization method 2  
    w1_phi_a_hat_new = (sub1rhs1_a_hat) ...
                    ./ (1 / (dt * M_a) + epsilon.*(1 + S3).*((repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)).^2) + S1./epsilon.^3 + S2./epsilon.*(repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)));
    w2_phi_a_hat_new = (sub2rhs1_a_hat) ...
                    ./ (1 / (dt * M_a) + epsilon.*(1 + S3).*((repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)).^2) + S1./epsilon.^3 + S2./epsilon.*(repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)));

    w1_phi_b_hat_new = (sub1rhs1_b_hat) ...
                    ./ (1 / (dt * M_b) + epsilon.*(1 + S3).*((repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)).^2) + S1./epsilon.^3 + S2./epsilon.*(repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)));
    w2_phi_b_hat_new = (sub2rhs1_b_hat) ...
                    ./ (1 / (dt * M_b) + epsilon.*(1 + S3).*((repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)).^2) + S1./epsilon.^3 + S2./epsilon.*(repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)));

    w1_phi_c_hat_new = (sub1rhs1_c_hat) ...
                    ./ (1 / (dt * M_c) + epsilon.*(1 + S3).*((repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)).^2) + S1./epsilon.^3 + S2./epsilon.*(repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)));
    w2_phi_c_hat_new = (sub2rhs1_c_hat) ...
                    ./ (1 / (dt * M_c) + epsilon.*(1 + S3).*((repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)).^2) + S1./epsilon.^3 + S2./epsilon.*(repmat(Dx,1,ny-1) / (Lx^2) + repmat(Dy.',nx-1,1) / (Ly^2)));

    phi_a1_new_hat = Vx * w1_phi_a_hat_new * Vy.';
    phi_a2_new_hat = Vx * w2_phi_a_hat_new * Vy.';

    phi_b1_new_hat = Vx * w1_phi_b_hat_new * Vy.';
    phi_b2_new_hat = Vx * w2_phi_b_hat_new * Vy.';

    phi_c1_new_hat = Vx * w1_phi_c_hat_new * Vy.';
    phi_c2_new_hat = Vx * w2_phi_c_hat_new * Vy.';

    %% end   ->->-> Full Diagoizatioin

    phi_a1_new = phix * phi_a1_new_hat * phiy.';
    phi_a2_new = phix * phi_a2_new_hat * phiy.';

    phi_b1_new = phix * phi_b1_new_hat * phiy.';
    phi_b2_new = phix * phi_b2_new_hat * phiy.';

    phi_c1_new = phix * phi_c1_new_hat * phiy.';
    phi_c2_new = phix * phi_c2_new_hat * phiy.';

    % Step2
    xi_a = fun_inner_LGA(omega(phi_a_star,phi_a_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy),phi_a0-phi_a1_new, weigx, weigy, Lx, Ly) ...
            ./ fun_inner_LGA(omega(phi_a_star,phi_a_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy),phi_a2_new, weigx, weigy, Lx, Ly);

    xi_a = fsolve(@(xi_a)non_fun_xi(xi_a,phi_a1_new,phi_a1_new_hat,phi_a2_new,phi_a2_new_hat,phi_a00,phi_a00_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy),xi_a,...
                   opts);

    xi_b = fun_inner_LGA(omega(phi_b_star,phi_b_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy),phi_b0-phi_b1_new, weigx, weigy, Lx, Ly) ...
            ./ fun_inner_LGA(omega(phi_b_star,phi_b_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy),phi_b2_new, weigx, weigy, Lx, Ly);

    xi_b = fsolve(@(xi_b)non_fun_xi(xi_b,phi_b1_new,phi_b1_new_hat,phi_b2_new,phi_b2_new_hat,phi_b00,phi_b00_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy),xi_b,...
                   opts);

    xi_c = fun_inner_LGA(omega(phi_c_star,phi_c_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy),phi_c0-phi_c1_new, weigx, weigy, Lx, Ly) ...
            ./ fun_inner_LGA(omega(phi_c_star,phi_c_star_hat, Lx, Ly, phix, phiy, d2phix, d2phiy),phi_c2_new, weigx, weigy, Lx, Ly);

    xi_c = fsolve(@(xi_c)non_fun_xi(xi_c,phi_c1_new,phi_c1_new_hat,phi_c2_new,phi_c2_new_hat,phi_c00,phi_c00_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy),xi_c,...
                   opts);

    % Step 3
    phi_a = phi_a1_new + xi_a*phi_a2_new;
    phi_b = phi_b1_new + xi_b*phi_b2_new;
    phi_c = phi_c1_new + xi_c*phi_c2_new;

    F_a_hat = phix.' * weigdx * phi_a * weigdy * phiy;
    phi_a_hat = Massx \ F_a_hat / Massy.';

    F_b_hat = phix.' * weigdx * phi_b * weigdy * phiy;
    phi_b_hat = Massx \ F_b_hat / Massy.';

    F_c_hat = phix.' * weigdx * phi_c * weigdy * phiy;
    phi_c_hat = Massx \ F_c_hat / Massy.';

    % phi_2 = phix * phi2_hat * phiy.';
    eta = fun_eta(eta0,alpha,xi_a,xi_b,xi_c,phi_a,phi_a_hat,phi_b,phi_b_hat,phi_c,phi_c_hat,phi_a0,phi_a0_hat,phi_b0,phi_b0_hat,phi_c0,phi_c0_hat, k_a,k_b,k_c, delta_Area_a,delta_Area_b,delta_Area_c, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy);

    phi_a0 = phi_a; phi_b0 = phi_b; phi_c0 = phi_c;
    eta0 = eta;
    % mu0 = mu;


    % 记录 xi 值
    if 1 == option.saveflag || 1 == option.energyflag
        fprintf(out_xi_eta, '%14.6e  %.10e  %.10e  %.10e  %.10e\n', t, xi_a, xi_b, xi_c, eta);
    end

    if 1 == option.energyflag
        calculate_energy1(out1,out2,t,phi_a, phi_a_hat,phi_b, phi_b_hat,phi_c, phi_c_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigx, weigy);
    end

    if  0 == mod(nt,nsave)
        if 1 == option.printflag
            timeElapsed = toc(tstart);
            fprintf('xi_a=%.4e,xi_b=%.4e,xi_c=%.4e,eta=%.4e,epsilon=%.3f,t=%.5f/%.4f, dt=%.2e, Nx=%d, Ny=%d, timeElapsed=%f\n',xi_a,xi_b,xi_c,eta,epsilon,t,T,dt,nx,ny,timeElapsed);
        end

        if 1 == option.saveflag
            if ~exist(dir_data,'dir')
                mkdir(dir_data);
            end
            ss1_a = [dir_data '/phi_a_t=' num2str(t) '.txt'];
            ss1_b = [dir_data '/phi_b_t=' num2str(t) '.txt'];
            ss1_c = [dir_data '/phi_c_t=' num2str(t) '.txt'];
            writematrix(phi_a0,ss1_a,'Delimiter',' ');
            writematrix(phi_b0,ss1_b,'Delimiter',' ');
            writematrix(phi_c0,ss1_c,'Delimiter',' ');
        end

        nfigure = nfigure +1;
        if 1 == option.plotflag
            if 1 == option.vtkflag
                write_vtk_grid_values(dir_data,wx,wy,nt,phi0);
            end
            if 1 == option.saveflag
                showsolution_2D(nfigure,X,Y,phi_a-phi_b-phi_c,t,dir_fig);
            else
                showsolution_2D(nfigure,X,Y,phi_a-phi_b-phi_c,t);
            end
        end
    end

end

if 1 == option.savefinal
    name=['phi_e',num2str(pde.epsilon),'M_a',num2str(pde.M_a),'S1=',num2str(pde.S1),...
        'Nx=',num2str(nx),'Ny=',num2str(ny),'dt=',num2str(dt)];
    filename=[name '.mat'];
    save(filename,'epsilon','X','Y','Lx','Ly','weigx','weigy','nx','ny','dt','T', ...
        'phi_a','phi_b','phi_c','domain');
end

% fclose_xi
if 1 == option.saveflag || 1 == option.energyflag
    fclose(out_xi_eta);
end

if 1 == option.energyflag
    fclose(out1);
    fclose(out2);
end
end


function result = fun_inner_LGA(f, g, weigx, weigy, Lx, Ly)
    result = Lx * Ly * weigx.' * (f .* g) * weigy;
end

function result = W_fun(phi, phi_hat, Lx, Ly, dphix, phiy, dphiy, phix)
global epsilon
dxphi   = dphix / Lx * phi_hat * phiy.'; % [Kpx, Kpy]
dyphi   = phix * phi_hat * dphiy.' / Ly; % [Kpx, Kpy]
grad_phi_sq = dxphi.^2 + dyphi.^2;
result = 6./epsilon.^2.*phi.^2.*grad_phi_sq ...
         - 2/epsilon.^2.*grad_phi_sq ...
         + 1/epsilon.^4.*(f(phi)).^2;
result = result.*epsilon/2;
end

function result = wi_tilde_fun(phi, phi_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigdx, weigdy, Massx, Massy)
global epsilon
    dxphi   = dphix / Lx * phi_hat * phiy.';
    dyphi   = phix * phi_hat * dphiy.' / Ly;
    d2xphi   = d2phix / (Lx^2) * phi_hat * phiy.';
    d2yphi   = phix * phi_hat * d2phiy.' / (Ly^2);
    grad_phi_sq = dxphi.^2 + dyphi.^2;

    Fx_hat = phix.' * weigdx * ( (phi.^2) .* dxphi ) * weigdy * phiy;
    phi_phix_hat = Massx \ Fx_hat / Massy.';

    Fy_hat = phix.' * weigdx * ( (phi.^2) .* dyphi ) * weigdy * phiy;
    phi_phiy_hat = Massx \ Fy_hat / Massy.';

    div_term = dphix / Lx * phi_phix_hat * phiy.' + phix *  phi_phiy_hat * dphiy.' / Ly;
    lap_phi = d2xphi + d2yphi;
    result = 6./epsilon.*(phi .* grad_phi_sq - div_term) ...
             + 2/epsilon.*lap_phi ...
             + 1/epsilon.^3.*f(phi).*f_der(phi);
end

function result = omega(phi, phi_hat, Lx, Ly, phix, phiy, d2phix, d2phiy)
global epsilon
    d2xphi   = d2phix / (Lx^2) * phi_hat * phiy.';
    d2yphi   = phix * phi_hat * d2phiy.' / (Ly^2);
    lap_phi = d2xphi + d2yphi;
    result = -epsilon*lap_phi + 1/epsilon.*f(phi);
end

function [k_a, k_b, k_c] = fun_k(phi_a_star,phi_a_star_hat,phi_b_star,phi_b_star_hat,phi_c_star,phi_c_star_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigdx, weigdy, Massx, Massy)
global C_ab C_ba C_ac C_ca C_bc C_cb
k_a = wi_tilde_fun(phi_a_star,phi_a_star_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigdx, weigdy, Massx, Massy) ...
        - C_ab*phi_a_star.*(phi_b_star.^2-1) - C_ac*phi_a_star.*(phi_c_star.^2-1);
k_b = wi_tilde_fun(phi_b_star,phi_b_star_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigdx, weigdy, Massx, Massy) ...
        - C_ba*phi_b_star.*(phi_a_star.^2-1) - C_bc*phi_b_star.*(phi_c_star.^2-1);
k_c = wi_tilde_fun(phi_c_star,phi_c_star_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigdx, weigdy, Massx, Massy) ...
        - C_ca*phi_c_star.*(phi_a_star.^2-1) - C_cb*phi_c_star.*(phi_b_star.^2-1);
end

function result = fun_bar(k, weigx, weigy, Lx, Ly)
result  = k - Lx * Ly * weigx.' * k * weigy / (2*Lx*2*Ly);
end

function [] = calculate_energy1(out1,out2,t,phi_a, phi_a_hat,phi_b, phi_b_hat,phi_c, phi_c_hat, Lx, Ly, dphix, phiy, dphiy, phix, d2phix, d2phiy, weigx, weigy)
global epsilon C_ab C_ac C_bc

d2xphi_a   = d2phix / (Lx^2) * phi_a_hat * phiy.';
d2yphi_a   = phix * phi_a_hat * d2phiy.' / (Ly^2);
lap_phi_a = d2xphi_a + d2yphi_a;

d2xphi_b   = d2phix / (Lx^2) * phi_b_hat * phiy.';
d2yphi_b   = phix * phi_b_hat * d2phiy.' / (Ly^2);
lap_phi_b = d2xphi_b + d2yphi_b;

d2xphi_c   = d2phix / (Lx^2) * phi_c_hat * phiy.';
d2yphi_c   = phix * phi_c_hat * d2phiy.' / (Ly^2);
lap_phi_c = d2xphi_c + d2yphi_c;

% energy_1 = fun_inner_LGA(1,(lap_phi - 1./epsilon.^2.*f(phi)).^2, weigx, weigy, Lx, Ly);

energy_nonlinear = fun_inner_LGA(1,W_fun(phi_a, phi_a_hat, Lx, Ly, dphix, phiy, dphiy, phix), weigx, weigy, Lx, Ly) ...
                + fun_inner_LGA(1,W_fun(phi_b, phi_b_hat, Lx, Ly, dphix, phiy, dphiy, phix), weigx, weigy, Lx, Ly) ...
                + fun_inner_LGA(1,W_fun(phi_c, phi_c_hat, Lx, Ly, dphix, phiy, dphiy, phix), weigx, weigy, Lx, Ly) ...
                + fun_inner_LGA(1, - C_ab./2.*(phi_a.^2-1).*(phi_b.^2-1), weigx, weigy, Lx, Ly) ...
                + fun_inner_LGA(1, - C_ac./2.*(phi_a.^2-1).*(phi_c.^2-1), weigx, weigy, Lx, Ly) ...
                + fun_inner_LGA(1, - C_bc./2.*(phi_b.^2-1).*(phi_c.^2-1), weigx, weigy, Lx, Ly);
energy_linear = 1./2.*epsilon.*fun_inner_LGA(1,lap_phi_a.^2 + lap_phi_b.^2 + lap_phi_c.^2, weigx, weigy, Lx, Ly);

energy_original = energy_linear + energy_nonlinear;

energy_original_discret = energy_linear + energy_nonlinear;
% energy_modified = energy_part1 + energy_part2 + eta./alpha;

mass_a    = fun_inner_LGA(1,phi_a, weigx, weigy, Lx, Ly);
mass_b    = fun_inner_LGA(1,phi_b, weigx, weigy, Lx, Ly);
mass_c    = fun_inner_LGA(1,phi_c, weigx, weigy, Lx, Ly);
surface_a = Area(phi_a, phi_a_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy);
surface_b = Area(phi_b, phi_b_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy);
surface_c = Area(phi_c, phi_c_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy);

mass      = mass_a + mass_b + mass_c;
surface   = surface_a + surface_b + surface_c;

fprintf(out1,'%14.6e  %.8f %.8f \n',t,mass,surface);
fprintf(out2,'%14.6e  %f  %f\n',t,energy_original,energy_original_discret);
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

function result = Area(phi, phi_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy)
global epsilon
    dxphi   = dphix / Lx * phi_hat * phiy.';
    dyphi   = phix * phi_hat * dphiy.' / Ly;
    grad_phi_sq = dxphi.^2 + dyphi.^2;
    A_phi = epsilon./2.*grad_phi_sq+1/epsilon.*F(phi);
    result = fun_inner_LGA(1, A_phi, weigx, weigy, Lx, Ly);
end

function r = non_fun_xi(xi,phi_new1,phi_new1_hat,phi_new2,phi_new2_hat,phi0,phi0_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy)
    left = Area(phi_new1+xi.*phi_new2,phi_new1_hat+xi.*phi_new2_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy);
    right = Area(phi0,phi0_hat, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy);
    r = left - right;
end

function r = fun_eta(eta0,alpha,xi_a,xi_b,xi_c,phi_a,phi_a_hat,phi_b,phi_b_hat,phi_c,phi_c_hat,phi_a0,phi_a0_hat,phi_b0,phi_b0_hat,phi_c0,phi_c0_hat, k_a,k_b,k_c, delta_Area_a,delta_Area_b,delta_Area_c, Lx, Ly, dphix, phiy, dphiy, phix, weigx, weigy)
global C_ab C_ac C_bc
    left = fun_inner_LGA(1,W_fun(phi_a,phi_a_hat, Lx, Ly, dphix, phiy, dphiy, phix)+W_fun(phi_b,phi_b_hat, Lx, Ly, dphix, phiy, dphiy, phix)+W_fun(phi_c,phi_c_hat, Lx, Ly, dphix, phiy, dphiy, phix) ...
            - (W_fun(phi_a0,phi_a0_hat, Lx, Ly, dphix, phiy, dphiy, phix)+W_fun(phi_b0,phi_b0_hat, Lx, Ly, dphix, phiy, dphiy, phix)+W_fun(phi_c0,phi_c0_hat, Lx, Ly, dphix, phiy, dphiy, phix)), weigx, weigy, Lx, Ly) ...
            + fun_inner_LGA(1, - C_ab./2.*(phi_a.^2-1).*(phi_b.^2-1) - (- C_ab./2.*(phi_a0.^2-1).*(phi_b0.^2-1)), weigx, weigy, Lx, Ly) ...
            + fun_inner_LGA(1, - C_ac./2.*(phi_a.^2-1).*(phi_c.^2-1) - (- C_ac./2.*(phi_a0.^2-1).*(phi_c0.^2-1)), weigx, weigy, Lx, Ly) ...
            + fun_inner_LGA(1, - C_bc./2.*(phi_b.^2-1).*(phi_c.^2-1) - (- C_bc./2.*(phi_b0.^2-1).*(phi_c0.^2-1)), weigx, weigy, Lx, Ly);
    right = eta0.*fun_inner_LGA(k_a,phi_a-phi_a0, weigx, weigy, Lx, Ly) + eta0.*fun_inner_LGA(k_b,phi_b-phi_b0, weigx, weigy, Lx, Ly) + eta0.*fun_inner_LGA(k_c,phi_c-phi_c0, weigx, weigy, Lx, Ly) ...
            - xi_a.*fun_inner_LGA(delta_Area_a,phi_a-phi_a0, weigx, weigy, Lx, Ly) - xi_b.*fun_inner_LGA(delta_Area_b,phi_b-phi_b0, weigx, weigy, Lx, Ly) - xi_c.*fun_inner_LGA(delta_Area_c,phi_c-phi_c0, weigx, weigy, Lx, Ly);
    r = eta0 + alpha * (-left + right);
end
