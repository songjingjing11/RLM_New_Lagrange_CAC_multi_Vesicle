close all;
clear; clc;

% add path
addpath('../','-begin');

domain.left   = 0;
domain.right  = 2*pi;
domain.bottom = 0;
domain.top    = 2*pi;

Lx = (domain.right - domain.left)/2;
Ly = (domain.top   - domain.bottom)/2;

N  = 128;
Nx = N;
Ny = N;

% Parameters
% para.epsilon = 0.07;
para.M_a  = 0.1;   % Mobility
para.M_b  = 0.1;
para.M_c  = 0.1;
para.M_d  = 0.1;
para.C_ab = 100;
para.C_ba = 100;
para.C_ac = 100;
para.C_ca = 100;
para.C_ad = 100;
para.C_da = 100;
para.C_bc = 100;
para.C_cb = 100;
para.C_bd = 100;
para.C_db = 100;
para.C_cd = 100;
para.C_dc = 100;
para.epsilon = 6*pi/128;
para.alpha = 1e-8;

% delete *.mat
for kk = 1:2
    if 1 == kk
        para.S1 = 0;
        para.S2 = 0;
        para.S3 = 0;
    elseif 2 == kk
        para.S1 = 10;
        para.S2 = 10;
        para.S3 = 2;
    end

    PDE = 'data1';

    if 1 == strcmp(PDE,'data1')
        T = 0.002;
        dt_array = 0.001./2.^(0:6)';
        dt_ref = dt_array(end)/10;
        para.C0 = 1000; % SAV
        pde = ex02_2D_Vesicles_data(para);
    end

    if 1 == strcmp(PDE,'data2')
        T = 0.0001;
        dt_array = 0.0001./2.^(3:8)';
        dt_ref = 1e-9;
        para.C0 = 1000; % SAV
        pde = pde03_Vesicles_data(para);
    end

    % Time: dt T

    t0 = 0;
    tsave = 0.2*T;

    maxIt = length(dt_array);

    %% option
    option.plotflag  = 0;
    option.printflag = 1;
    option.vtkflag  = 0;
    option.saveflag  = 0;
    option.savefinal  = 1;
    option.energyflag = 0;
    option.tol = 1e-14;
    option.tolit = 1e-11;
    option.maxit = 2000;

    %% Run:
    delete *.mat
    if ~isfield(pde,'exactphi_a') || ~isfield(pde,'rhsf_a')
        time = struct('T',T,'t0',t0,'dt',dt_ref,'tsave',tsave);
        multi_4_CAC_Vesicles_LGA_2D_BDF_RLM_LM(pde,domain,Nx,Ny,time,option);
    end
    for k = 1:maxIt
        dt = dt_array(k);
        time = struct('T',T,'t0',t0,'dt',dt,'tsave',tsave);
        multi_4_CAC_Vesicles_LGA_2D_BDF_RLM_LM(pde,domain,Nx,Ny,time,option);
    end

    %% Compute order of convergence
    error_phi=zeros(maxIt,1);
    order_phi=zeros(maxIt,1);
    error_phi_a=zeros(maxIt,1);
    order_phi_a=zeros(maxIt,1);
    error_phi_b=zeros(maxIt,1);
    order_phi_b=zeros(maxIt,1);
    error_phi_c=zeros(maxIt,1);
    order_phi_c=zeros(maxIt,1);
    error_phi_d=zeros(maxIt,1);
    order_phi_d=zeros(maxIt,1);
    if ~isfield(pde,'exactphi_a') || ~isfield(pde,'rhsf_a')
        name=['phi_e',num2str(pde.epsilon),'M_a',num2str(pde.M_a),'S1=',num2str(pde.S1),...
            'Nx=',num2str(Nx),'Ny=',num2str(Ny),'dt=',num2str(dt_ref)];
        filename=[name '.mat'];
        load(filename,'phi_a','phi_b','phi_c','phi_d');
        phi_a_exact = phi_a;
        phi_b_exact = phi_b;
        phi_c_exact = phi_c;
        phi_d_exact = phi_d;
        clear phi_a phi_b phi_c phi_d;
        fprintf('Accuracy test with reference solution. alpha = %.2e\n',pde.alpha);
    end
    for k = 1:maxIt
        dt = dt_array(k);
        name=['phi_e',num2str(pde.epsilon),'M_a',num2str(pde.M_a),'S1=',num2str(pde.S1),...
            'Nx=',num2str(Nx),'Ny=',num2str(Ny),'dt=',num2str(dt)];
        filenamek=[name '.mat'];
        load(filenamek,'phi_a','phi_b','phi_c','phi_d','X','Y','Lx','Ly','weigx','weigy');

        if ~exist('phi_a_exact','var') && ~exist('psi_exact','var')
            phi_a_exact = pde.exactphi_a(X,Y,T);
            phi_b_exact = pde.exactphi_b(X,Y,T);
            phi_c_exact = pde.exactphi_c(X,Y,T);
            phi_d_exact = pde.exactphi_d(X,Y,T);
            fprintf('Accuracy test with exact solution. alpha = %.2e\n',pde.alpha);
        end

        error_phi_a(k) = sqrt(Lx * Ly * weigx.' * ( phi_a - phi_a_exact).^2 * weigy);   % L2
        error_phi_b(k) = sqrt(Lx * Ly * weigx.' * ( phi_b - phi_b_exact).^2 * weigy);
        error_phi_c(k) = sqrt(Lx * Ly * weigx.' * ( phi_c - phi_c_exact).^2 * weigy);
        error_phi_d(k) = sqrt(Lx * Ly * weigx.' * ( phi_d - phi_d_exact).^2 * weigy);
        error_phi(k) = (error_phi_a(k) + error_phi_b(k) + error_phi_c(k) + error_phi_d(k))./4;
        clear phi_a phi_b phi_c phi_d;
    end
    order_phi_a(2:maxIt) = log(error_phi_a(1:maxIt-1)./error_phi_a(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));
    order_phi_b(2:maxIt) = log(error_phi_b(1:maxIt-1)./error_phi_b(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));
    order_phi_c(2:maxIt) = log(error_phi_c(1:maxIt-1)./error_phi_c(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));
    order_phi_d(2:maxIt) = log(error_phi_d(1:maxIt-1)./error_phi_d(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));
    order_phi(2:maxIt) = log(error_phi(1:maxIt-1)./error_phi(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));

    %% Display error and order
    if 0 ~= para.S1
        fprintf('Stabilized method\n');
    end
    fprintf('Error_phi_a and phi_b and phi_c and phi_d\n  dt         & Err_L2_phi_a &  Order_a  & Err_L2_phi_b &  Order_b  & Err_L2_phi_c &  Order_c  & Err_L2_phi_d &  Order_d  \n');
    for k = 1:maxIt
        fprintf('%.4e\t  %.6e\t  %.4f    %.6e\t  %.4f    %.6e\t  %.4f    %.6e\t  %.4f \n',dt_array(k),error_phi_a(k),order_phi_a(k),error_phi_b(k),order_phi_b(k),error_phi_c(k),order_phi_c(k),error_phi_d(k),order_phi_d(k));
    end

    fprintf('\nError_phi\n  dt    &   Error_L2   &  Order \n');
    for k = 1:maxIt
        fprintf('%.5e  &  %.4e  &  %.2f \n',dt_array(k),error_phi(k),order_phi(k));
    end

    % %% Plot
    % figure(2)
    % hh=loglog(dt_array,error,'*-');
    % xlabel('Time step $\delta t$','Interpreter','latex');
    % %  ylabel('Error\_max')
    % ylabel('$L^2$ error','Interpreter','latex');
    % grid on;
    % hold on;

    %% Save error and order
    name=['phi_e',num2str(para.epsilon),...
        'M_a',num2str(pde.M_a),'S1=',num2str(pde.S1),'Nx=',num2str(Nx),'Ny=',num2str(Ny),'.txt'];
    T = table(dt_array,error_phi);
    writetable(T,name);
end

%% results: xi_a=-8.7187e+01,xi_b=-8.7187e+01,xi_c=-8.7187e+01,xi_d=-8.7187e+01,eta=1.0000e+00,epsilon=0.147,t=0.00163/0.0020, dt=1.56e-05, Nx=128, Ny=128, timeElapsed=21.341692

%% Accuracy test with reference solution. alpha = 1.00e-08
% Error_phi_a and phi_b and phi_c and phi_d
%   dt         & Err_L2_phi_a &  Order_a  & Err_L2_phi_b &  Order_b  & Err_L2_phi_c &  Order_c  & Err_L2_phi_d &  Order_d  
% 1.0000e-03	  1.063906e-05	  0.0000    1.063906e-05	  0.0000    1.063906e-05	  0.0000    1.063906e-05	  0.0000 
% 5.0000e-04	  2.958979e-06	  1.8462    2.958979e-06	  1.8462    2.958979e-06	  1.8462    2.958979e-06	  1.8462 
% 2.5000e-04	  7.457091e-07	  1.9884    7.457091e-07	  1.9884    7.457091e-07	  1.9884    7.457091e-07	  1.9884 
% 1.2500e-04	  1.859662e-07	  2.0036    1.859662e-07	  2.0036    1.859662e-07	  2.0036    1.859662e-07	  2.0036 
% 6.2500e-05	  4.643628e-08	  2.0017    4.643628e-08	  2.0017    4.643628e-08	  2.0017    4.643628e-08	  2.0017 
% 3.1250e-05	  1.160486e-08	  2.0005    1.160486e-08	  2.0005    1.160486e-08	  2.0005    1.160486e-08	  2.0005 
% 1.5625e-05	  2.901569e-09	  1.9998    2.901569e-09	  1.9998    2.901569e-09	  1.9998    2.901569e-09	  1.9998 
% 
% Error_phi
%   dt    &   Error_L2   &  Order 
% 1.00000e-03  &  1.0639e-05  &  0.00 
% 5.00000e-04  &  2.9590e-06  &  1.85 
% 2.50000e-04  &  7.4571e-07  &  1.99 
% 1.25000e-04  &  1.8597e-07  &  2.00 
% 6.25000e-05  &  4.6436e-08  &  2.00 
% 3.12500e-05  &  1.1605e-08  &  2.00 
% 1.56250e-05  &  2.9016e-09  &  2.00 
% 
% Stabilized method
% Error_phi_a and phi_b and phi_c and phi_d
%   dt         & Err_L2_phi_a &  Order_a  & Err_L2_phi_b &  Order_b  & Err_L2_phi_c &  Order_c  & Err_L2_phi_d &  Order_d  
% 1.0000e-03	  3.538783e-04	  0.0000    3.538783e-04	  0.0000    3.538783e-04	  0.0000    3.538783e-04	  0.0000 
% 5.0000e-04	  1.239826e-04	  1.5131    1.239826e-04	  1.5131    1.239826e-04	  1.5131    1.239826e-04	  1.5131 
% 2.5000e-04	  3.319160e-05	  1.9012    3.319160e-05	  1.9012    3.319160e-05	  1.9012    3.319160e-05	  1.9012 
% 1.2500e-04	  8.446626e-06	  1.9744    8.446626e-06	  1.9744    8.446626e-06	  1.9744    8.446626e-06	  1.9744 
% 6.2500e-05	  2.132558e-06	  1.9858    2.132558e-06	  1.9858    2.132558e-06	  1.9858    2.132558e-06	  1.9858 
% 3.1250e-05	  5.351586e-07	  1.9945    5.351586e-07	  1.9945    5.351586e-07	  1.9945    5.351586e-07	  1.9945 
% 1.5625e-05	  1.331951e-07	  2.0064    1.331951e-07	  2.0064    1.331951e-07	  2.0064    1.331951e-07	  2.0064 
% 
% Error_phi
%   dt    &   Error_L2   &  Order 
% 1.00000e-03  &  3.5388e-04  &  0.00 
% 5.00000e-04  &  1.2398e-04  &  1.51 
% 2.50000e-04  &  3.3192e-05  &  1.90 
% 1.25000e-04  &  8.4466e-06  &  1.97 
% 6.25000e-05  &  2.1326e-06  &  1.99 
% 3.12500e-05  &  5.3516e-07  &  1.99 
% 1.56250e-05  &  1.3320e-07  &  2.01 