close all;
clear; clc;

close all;
clear; clc;

% add path
% addpath('../','-begin');
addpath('F:\matlab\matlab_FFT\FFT\multi_CAC_Vesicle_CSAV_ok\Multi_CAC_Vesicle_CSAV_LM_ok');

% Space: Domain and N
domain.xleft   = 0;
domain.xright  = 2*pi;
domain.yleft   = 0;
domain.yright  = 2*pi;
domain.zleft   = 0;
domain.zright  = 2*pi;

% scheme1 = 'MSAV';
scheme1 = 'CSAV';

% scheme2 = '_1st';   % First-order scheme
scheme2 = '_bdf2';  % Second-order BDF scheme

scheme = [scheme1 , scheme2];

if  1 == strcmp(scheme1,'MSAV')
% MSAV Parameters

Lx = domain.xright - domain.xleft;
Ly = domain.yright - domain.yleft;
Lz = domain.zright - domain.zleft;

para.C0 = 100000; % SAV
para.C1 = 10; % SAV
para.Lx = Lx;
para.Ly = Ly;
para.Lz = Lz;
para.epsilon = 0.07;
para.gamma_a = 0.1;
para.gamma_b = 0.1;
para.C_ab = 50;
para.C_ba = 50;
para.M = 4e2;
para.S1 = 10;
para.S2 = 10;
para.S3 = 2;

para.name = [scheme,'_ex02_Vesicles_data'];
pde = ex03_2_Vesicles_data(para);

else
% Parameters
para.M_a = 1;
para.M_b = 1;
para.C_ab = 50;
para.C_ba = 50;
para.epsilon = 6*pi/128;
para.alpha = 1e-15;
para.S1 = 10;
para.S2 = 10;
para.S3 = 2;

para.name = [scheme,'_ex02_Vesicles_data'];
pde = ex02_Vesicles_data(para);

end

    N  = 64;
    T = 4;
    array = 0:4;
    dt_array = 0.01./2.^array';


Nx = N;
Ny = N;
Nz = N;

% Time: dt T
t0 = 0;
tsave = 0.5*T;

maxIt = length(dt_array);

%% option
option.plotflag   = 0;
option.printflag  = 1;
option.vtkflag    = 0;
option.saveflag   = 0;
option.savefinal  = 0;
option.energyflag = 1;
option.tol = 1e-14;
option.tolit = 1e-11;
option.maxit = 2000;

if 1 == strcmp(scheme,'MSAV_1st')
    solver_fun = @multi_2_CAC_Vesicle_3D_First_order_MSAV;
elseif 1 == strcmp(scheme,'MSAV_bdf2')
    solver_fun = @multi_2_CAC_Vesicle_3D_BDF_MSAV;
elseif 1 == strcmp(scheme,'CSAV_1st')
    solver_fun = @multi_2_CAC_Vesicles_3D_First_order_RLM_LM;
elseif 1 == strcmp(scheme,'CSAV_bdf2')
    solver_fun = @multi_2_CAC_Vesicles_3D_BDF_RLM_LM;
end


%% Run:
% delete *.mat
if ~isfield(pde,'exactphi') || ~isfield(pde,'rhsf')
    for k = 1:maxIt
        dt = dt_array(k);
        time = struct('T',T,'t0',t0,'dt',dt,'tsave',tsave);
        solver_fun(pde,domain,Nx,Ny,Nz,time,option);
    end
end

