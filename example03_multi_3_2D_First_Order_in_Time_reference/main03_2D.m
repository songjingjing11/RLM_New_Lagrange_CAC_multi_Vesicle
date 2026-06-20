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
para.C_ab = 100;
para.C_ba = 100;
para.C_ac = 100;
para.C_ca = 100;
para.C_bc = 100;
para.C_cb = 100;
para.epsilon = 6*pi/128;
para.alpha = 0.00001;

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
        multi_3_CAC_Vesicles_LGA_2D_First_order_RLM_LM(pde,domain,Nx,Ny,time,option);
    end
    for k = 1:maxIt
        dt = dt_array(k);
        time = struct('T',T,'t0',t0,'dt',dt,'tsave',tsave);
        multi_3_CAC_Vesicles_LGA_2D_First_order_RLM_LM(pde,domain,Nx,Ny,time,option);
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
    if ~isfield(pde,'exactphi_a') || ~isfield(pde,'rhsf_a')
        name=['phi_e',num2str(pde.epsilon),'M_a',num2str(pde.M_a),'S1=',num2str(pde.S1),...
            'Nx=',num2str(Nx),'Ny=',num2str(Ny),'dt=',num2str(dt_ref)];
        filename=[name '.mat'];
        load(filename,'phi_a','phi_b','phi_c');
        phi_a_exact = phi_a;
        phi_b_exact = phi_b;
        phi_c_exact = phi_c;
        clear phi_a phi_b phi_c;
        fprintf('Accuracy test with reference solution. alpha = %f\n',pde.alpha);
    end
    for k = 1:maxIt
        dt = dt_array(k);
        name=['phi_e',num2str(pde.epsilon),'M_a',num2str(pde.M_a),'S1=',num2str(pde.S1),...
            'Nx=',num2str(Nx),'Ny=',num2str(Ny),'dt=',num2str(dt)];
        filenamek=[name '.mat'];
        load(filenamek,'phi_a','phi_b','phi_c','X','Y','Lx','Ly','weigx','weigy');

        if ~exist('phi_a_exact','var') && ~exist('psi_exact','var')
            phi_a_exact = pde.exactphi_a(X,Y,T);
            phi_b_exact = pde.exactphi_b(X,Y,T);
            phi_c_exact = pde.exactphi_c(X,Y,T);
            fprintf('Accuracy test with exact solution. alpha = %f\n',pde.alpha);
        end

        error_phi_a(k) = sqrt(Lx * Ly * weigx.' * ( phi_a - phi_a_exact).^2 * weigy);   % L2
        error_phi_b(k) = sqrt(Lx * Ly * weigx.' * ( phi_b - phi_b_exact).^2 * weigy);
        error_phi_c(k) = sqrt(Lx * Ly * weigx.' * ( phi_c - phi_c_exact).^2 * weigy);
        error_phi(k) = (error_phi_a(k) + error_phi_b(k) + error_phi_c(k))./3;
        clear phi_a phi_b phi_c;
    end
    order_phi_a(2:maxIt) = log(error_phi_a(1:maxIt-1)./error_phi_a(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));
    order_phi_b(2:maxIt) = log(error_phi_b(1:maxIt-1)./error_phi_b(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));
    order_phi_c(2:maxIt) = log(error_phi_c(1:maxIt-1)./error_phi_c(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));
    order_phi(2:maxIt) = log(error_phi(1:maxIt-1)./error_phi(2:maxIt))./log(dt_array(1:maxIt-1)./dt_array(2:maxIt));

    %% Display error and order
    if 0 ~= para.S1
        fprintf('Stabilized method\n');
    end
    fprintf('Error_phi_a and phi_b and phi_c\n  dt         & Err_L2_phi_a &  Order_a  & Err_L2_phi_b &  Order_b  & Err_L2_phi_c &  Order_c  \n');
    for k = 1:maxIt
        fprintf('%.4e\t  %.6e\t  %.4f    %.6e\t  %.4f    %.6e\t  %.4f \n',dt_array(k),error_phi_a(k),order_phi_a(k),error_phi_b(k),order_phi_b(k),error_phi_c(k),order_phi_c(k));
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

%% results: 

%% xi_a=-6.9233e+01,xi_b=-6.9233e+01,xi_c=-6.9233e+01,eta=9.9999e-01,epsilon=0.147,t=0.00163/0.0020, dt=1.56e-05, Nx=128, Ny=128, timeElapsed=5.419856
% Accuracy test with reference solution. alpha = 0.00001
% Error_phi_a and phi_b and phi_c
%   dt         & Err_L2_phi_a &  Order_a  & Err_L2_phi_b &  Order_b  & Err_L2_phi_c &  Order_c  
% 1.0000e-03	  2.225131e-05	  0.0000    2.225131e-05	  0.0000    2.225131e-05	  0.0000 
% 5.0000e-04	  1.120127e-05	  0.9902    1.120127e-05	  0.9902    1.120127e-05	  0.9902 
% 2.5000e-04	  5.585839e-06	  1.0038    5.585839e-06	  1.0038    5.585839e-06	  1.0038 
% 1.2500e-04	  2.754994e-06	  1.0197    2.754994e-06	  1.0197    2.754994e-06	  1.0197 
% 6.2500e-05	  1.334169e-06	  1.0461    1.334169e-06	  1.0461    1.334169e-06	  1.0461 
% 3.1250e-05	  6.233667e-07	  1.0978    6.233667e-07	  1.0978    6.233667e-07	  1.0978 
% 1.5625e-05	  2.698190e-07	  1.2081    2.698190e-07	  1.2081    2.698190e-07	  1.2081 
% 
% Error_phi
%   dt    &   Error_L2   &  Order 
% 1.00000e-03  &  2.2251e-05  &  0.00 
% 5.00000e-04  &  1.1201e-05  &  0.99 
% 2.50000e-04  &  5.5858e-06  &  1.00 
% 1.25000e-04  &  2.7550e-06  &  1.02 
% 6.25000e-05  &  1.3342e-06  &  1.05 
% 3.12500e-05  &  6.2337e-07  &  1.10 
% 1.56250e-05  &  2.6982e-07  &  1.21 
% 
% Stabilized method
% Error_phi_a and phi_b and phi_c
%   dt         & Err_L2_phi_a &  Order_a  & Err_L2_phi_b &  Order_b  & Err_L2_phi_c &  Order_c  
% 1.0000e-03	  4.931585e-04	  0.0000    4.931585e-04	  0.0000    4.931585e-04	  0.0000 
% 5.0000e-04	  3.063877e-04	  0.6867    3.063877e-04	  0.6867    3.063877e-04	  0.6867 
% 2.5000e-04	  1.740008e-04	  0.8163    1.740008e-04	  0.8163    1.740008e-04	  0.8163 
% 1.2500e-04	  9.292082e-05	  0.9050    9.292082e-05	  0.9050    9.292082e-05	  0.9050 
% 6.2500e-05	  4.763695e-05	  0.9639    4.763695e-05	  0.9639    4.763695e-05	  0.9639 
% 3.1250e-05	  2.364319e-05	  1.0107    2.364319e-05	  1.0107    2.364319e-05	  1.0107 
% 1.5625e-05	  1.128619e-05	  1.0669    1.128619e-05	  1.0669    1.128619e-05	  1.0669 
% 
% Error_phi
%   dt    &   Error_L2   &  Order 
% 1.00000e-03  &  4.9316e-04  &  0.00 
% 5.00000e-04  &  3.0639e-04  &  0.69 
% 2.50000e-04  &  1.7400e-04  &  0.82 
% 1.25000e-04  &  9.2921e-05  &  0.91 
% 6.25000e-05  &  4.7637e-05  &  0.96 
% 3.12500e-05  &  2.3643e-05  &  1.01 
% 1.56250e-05  &  1.1286e-05  &  1.07 