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

% Lx = domain.right - domain.left;
% Ly = domain.top   - domain.bottom;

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


para.name = 'ex19_Vesicles_BDF_data_50_eight_circles_FFT_multi_2';

PDE = 'data2';

if 1 == strcmp(PDE,'data2')
    N  = 64;
    T = 4;
    array = 3;
    dt_array = 0.01./2.^array';
    pde = ex02_Vesicles_data(para);
end

Nx = N;
Ny = N;
Nz = N;

% Time: dt T
t0 = 0;
tsave = 0.04*T;

maxIt = length(dt_array);

%% option
option.plotflag   = 0;
option.printflag  = 1;
option.vtkflag    = 0;
option.saveflag   = 1;
option.savefinal  = 0;
option.energyflag = 1;
option.tol = 1e-14;
option.tolit = 1e-11;
option.maxit = 2000;

%% Run:
delete *.mat
if ~isfield(pde,'exactphi') || ~isfield(pde,'rhsf')
    for k = 1:maxIt
        dt = dt_array(k);
        time = struct('T',T,'t0',t0,'dt',dt,'tsave',tsave);
        multi_2_CAC_Vesicles_3D_BDF_RLM_LM(pde,domain,Nx,Ny,Nz,time,option);
    end
end
