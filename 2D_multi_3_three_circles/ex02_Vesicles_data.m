function pde = ex02_Vesicles_data(para)
if nargin == 0
    epsilon = 1;
    M_a = 1;
    M_b = 1;
    M_c = 1;
    C_ab = 1;
    C_ba = 1;
    C_ac = 1;
    C_ca = 1;
    C_bc = 1;
    C_cb = 1;
    C0 = 0;
    alpha = 0.0001;
    s = 0;
    e2 = 0;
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
    if ~isfield(para,'alpha') || isempty(para.alpha)
        alpha = 0;
    else
        alpha = para.alpha;
    end
    if ~isfield(para,'C0') || isempty(para.C0)
        C0 = 0;
    else
        C0 = para.C0;
    end
    if ~isfield(para,'M') || isempty(para.M)
        M = 0;
    else
        M = para.M;
    end
    if ~isfield(para,'S') || isempty(para.S)
        S = 0;
    else
        S = para.S;
    end
    if ~isfield(para,'e2') || isempty(para.e2)
        e2 = 0;
    else
        e2 = para.e2;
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
        name = 'ex02_Vesicles_data';
    else
        name = para.name;
    end
end

pde = struct('epsilon',epsilon, ...
    'M_a',M_a, ...
    'M_b',M_b, ...
    'M_c',M_c, ...
    'C_ab',C_ab, ...
    'C_ba',C_ba, ...
    'C_ac',C_ac, ...
    'C_ca',C_ca, ...
    'C_bc',C_bc, ...
    'C_cb',C_cb, ...
    'C0',C0, ...
    'alpha',alpha, ...
    'M',M, ...
    'S',S, ...
    'e2',e2, ...
    'S1',S1, ...
    'S2',S2, ...
    'S3',S3, ...
    'initphi_a',@initphi_a, ...
    'initphi_b',@initphi_b, ...
    'initphi_c',@initphi_c, ...
    'name',name);

    function z = initphi_a(x,y)
        rl =[0.4,0.4,1];
        xl = [pi,pi,pi];
%         yl = [(1+0.284)*pi, (1-0.284)*pi];
        yl = [(1+0.13)*pi + 0.53, (1-0.13)*pi + 0.53, (1-0.384)*pi];
        rx = 1;
        ry = 1;

        z =  tanh((rl(1)-sqrt((x-xl(1)).^2./rx.^2+(y-yl(1)).^2./ry.^2))./(sqrt(2)*epsilon));
    end

    function z = initphi_b(x,y)
        rl =[0.4,0.4,1];
        xl = [pi,pi,pi];
%         yl = [(1+0.284)*pi, (1-0.284)*pi];
        yl = [(1+0.13)*pi + 0.53, (1-0.13)*pi + 0.53, (1-0.384)*pi];
        rx = 1;
        ry = 1;

        z = tanh((rl(2)-sqrt((x-xl(2)).^2./rx.^2+(y-yl(2)).^2./ry.^2))./(sqrt(2)*epsilon));
    end

    function z = initphi_c(x,y)
        rl =[0.4,0.4,1];
        xl = [pi,pi,pi];
%         yl = [(1+0.284)*pi, (1-0.284)*pi];
       yl = [(1+0.13)*pi + 0.53, (1-0.13)*pi + 0.53, (1-0.384)*pi];
        rx = 1;
        ry = 1;

        z = tanh((rl(3)-sqrt((x-xl(3)).^2./rx.^2+(y-yl(3)).^2./ry.^2))./(sqrt(2)*epsilon));
    end



end