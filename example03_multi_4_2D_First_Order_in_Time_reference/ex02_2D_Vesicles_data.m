function pde = ex02_2D_Vesicles_data(para)
if nargin == 0
    epsilon = 1;
    M_a = 1;
    M_b = 1;
    M_c = 1;
    M_d = 1;
    C_ab = 1;
    C_ba = 1;
    C_ac = 1;
    C_ca = 1;
    C_ad = 1;
    C_da = 1;
    C_bc = 1;
    C_cb = 1;
    C_bd = 1;
    C_db = 1;
    C_cd = 1;
    C_dc = 1;
    C0 = 0;
    alpha = 0.0001;
    beta_m = 1;
    M1  = 0;
    M2 = 0;
    S = 0;
    S1 = 0;
    S2 = 0;
    S3 = 0;
    name = '';
else
    if ~isstruct(para)
        exit('we need a struct data');
    end
    if ~isfield(para,'epsilon') || isempty(para.epsilon)
        epsilon = 1;
    else
        epsilon = para.epsilon;
    end
    if ~isfield(para,'M_a') || isempty(para.M_a)
        M_a = 1;
    else
        M_a = para.M_a;
    end
    if ~isfield(para,'M_b') || isempty(para.M_b)
        M_b = 1;
    else
        M_b = para.M_b;
    end
    if ~isfield(para,'M_c') || isempty(para.M_c)
        M_c = 1;
    else
        M_c = para.M_c;
    end
    if ~isfield(para,'M_d') || isempty(para.M_d)
        M_d = 1;
    else
        M_d = para.M_d;
    end
    if ~isfield(para,'C_ab') || isempty(para.C_ab)
        C_ab = 0;
    else
        C_ab = para.C_ab;
    end
    if ~isfield(para,'C_ba') || isempty(para.C_ba)
        C_ba = 0;
    else
        C_ba = para.C_ba;
    end
    if ~isfield(para,'C_ac') || isempty(para.C_ac)
        C_ac = 0;
    else
        C_ac = para.C_ac;
    end
    if ~isfield(para,'C_ca') || isempty(para.C_ca)
        C_ca = 0;
    else
        C_ca = para.C_ca;
    end
    if ~isfield(para,'C_ad') || isempty(para.C_ad)
        C_ad = 0;
    else
        C_ad = para.C_ad;
    end
    if ~isfield(para,'C_da') || isempty(para.C_da)
        C_da = 0;
    else
        C_da = para.C_da;
    end
    if ~isfield(para,'C_bc') || isempty(para.C_bc)
        C_bc = 0;
    else
        C_bc = para.C_bc;
    end
    if ~isfield(para,'C_cb') || isempty(para.C_cb)
        C_cb = 0;
    else
        C_cb = para.C_cb;
    end
    if ~isfield(para,'C_bd') || isempty(para.C_bd)
        C_bd = 0;
    else
        C_bd = para.C_bd;
    end
    if ~isfield(para,'C_db') || isempty(para.C_db)
        C_db = 0;
    else
        C_db = para.C_db;
    end
    if ~isfield(para,'C_cd') || isempty(para.C_cd)
        C_cd = 0;
    else
        C_cd = para.C_cd;
    end
    if ~isfield(para,'C_dc') || isempty(para.C_dc)
        C_dc = 0;
    else
        C_dc = para.C_dc;
    end
    if ~isfield(para,'C0') || isempty(para.C0)
        C0 = 0;
    else
        C0 = para.C0;
    end
    if ~isfield(para,'alpha') || isempty(para.alpha)
        alpha = 0;
    else
        alpha = para.alpha;
    end
    if ~isfield(para,'beta_m') || isempty(para.beta_m)
        beta_m = 1;
    else
        beta_m = para.beta_m;
    end
    if ~isfield(para,'M1') || isempty(para.M1)
        M1 = 0;
    else
        M1 = para.M1;
    end
    if ~isfield(para,'M2') || isempty(para.M2)
        M2 = 0;
    else
        M2 = para.M2;
    end
    if ~isfield(para,'S') || isempty(para.S)
        S = 1;
    else
        S = para.S;
    end
    if ~isfield(para,'S1') || isempty(para.S1)
        S1 = 0;
    else
        S1 = para.S1;
    end
    if ~isfield(para,'S2') || isempty(para.S2)
        S2 = 0;
    else
        S2 = para.S2;
    end
    if ~isfield(para,'S3') || isempty(para.S3)
        S3 = 0;
    else
        S3 = para.S3;
    end
    if ~isfield(para,'name') || isempty(para.name)
        name = 'ex02_2D_Vesicles_data';
    else
        name = para.name;
    end
end

pde = struct('epsilon',epsilon, ...
    'M_a',M_a, ...
    'M_b',M_b, ...
    'M_c',M_c, ...
    'M_d',M_d, ...
    'C_ab',C_ab, ...
    'C_ba',C_ba, ...
    'C_ac',C_ac, ...
    'C_ca',C_ca, ...
    'C_ad',C_ad, ...
    'C_da',C_da, ...
    'C_bc',C_bc, ...
    'C_cb',C_cb, ...
    'C_bd',C_bd, ...
    'C_db',C_db, ...
    'C_cd',C_cd, ...
    'C_dc',C_dc, ...
    'C0',C0, ...
    'alpha',alpha, ...
    'beta_m', beta_m, ... 
    'M1',M1, ...
    'M2',M2, ...
    'S',S, ...
    'S1',S1, ...
    'S2',S2, ...
    'S3',S3, ...
    'initphi_a',@initphi_a, ...
    'initphi_b',@initphi_b, ...
    'initphi_c',@initphi_c, ...
    'initphi_d',@initphi_d, ...
    'exactphi_a',@exactphi_a, ...
    'exactphi_b',@exactphi_b, ...
    'exactphi_c',@exactphi_c, ...
    'exactphi_d',@exactphi_d, ...
    'name',name);

    function z = initphi_a(x,y)
        z = exactphi_a(x,y,0);
    end

    function z = initphi_b(x,y)
        z = exactphi_b(x,y,0);
    end

    function z = initphi_c(x,y)
        z = exactphi_c(x,y,0);
    end

    function z = initphi_d(x,y)
        z = exactphi_d(x,y,0);
    end

    function z = exactphi_a(x,y,t)
        z = exp(-t).*cos(2.*x).*cos(2*y)./4;
%         z = (sin(2*x).*sin(2*y)/4+0.48).*(1-sin(t).^2/2);
    end

    function z = exactphi_b(x,y,t)
        z = exp(-t).*cos(2.*x).*cos(2*y)./4;
        %         z = (sin(2*x).*sin(2*y)/4+0.48).*(1-sin(t).^2/2);
    end

    function z = exactphi_c(x,y,t)
        z = exp(-t).*cos(2.*x).*cos(2*y)./4;
        %         z = (sin(2*x).*sin(2*y)/4+0.48).*(1-sin(t).^2/2);
    end

    function z = exactphi_d(x,y,t)
        z = exp(-t).*cos(2.*x).*cos(2*y)./4;
        %         z = (sin(2*x).*sin(2*y)/4+0.48).*(1-sin(t).^2/2);
    end
end