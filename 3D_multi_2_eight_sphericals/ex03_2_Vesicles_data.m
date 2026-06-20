function pde = ex03_2_Vesicles_data(para)
if nargin == 0
    epsilon = 1;
    gamma_a = 1;
    gamma_b = 1;
    C_ab = 1;
    C_ba = 1;
    C0 = 0;
    C1 = 0;
    M = 0;
    e1 = 0;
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
    if ~isfield(para,'gamma_a') || isempty(para.gamma_a)
        gamma_a = 1;
    else
        gamma_a = para.gamma_a;
    end
    if ~isfield(para,'gamma_b') || isempty(para.gamma_b)
        gamma_b = 1;
    else
        gamma_b = para.gamma_b;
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
    if ~isfield(para,'C0') || isempty(para.C0)
        C0 = 0;
    else
        C0 = para.C0;
    end
    if ~isfield(para,'C1') || isempty(para.C1)
        C1 = 0;
    else
        C1 = para.C1;
    end
    if ~isfield(para,'M') || isempty(para.M)
        M = 0;
    else
        M = para.M;
    end
    if ~isfield(para,'e1') || isempty(para.e1)
        e1 = 0;
    else
        e1 = para.e1;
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
        name = 'ex03_2_Vesicles_data';
    else
        name = para.name;
    end
end

pde = struct('epsilon',epsilon, ...
    'gamma_a',gamma_a, ...
    'gamma_b',gamma_b, ...
    'C_ab',C_ab, ...
    'C_ba',C_ba, ...
    'C0',C0, ...
    'C1',C1, ...
    'M',M, ...
    'e1',e1, ...
    'e2',e2, ...
    'S1',S1, ...
    'S2',S2, ...
    'S3',S3, ...
    'initphi_a',@initphi_a, ...
    'initphi_b',@initphi_b, ...
    'name',name);

    function z = initphi_a(x,y,z)
        rl = [0.8, 0.8, 0.8, 0.8];
        d = 0.4;
        xl = [(1-d+0.016)*pi, (1+d-0.016)*pi,(1-d+0.016)*pi, (1+d-0.016)*pi];
        yl = [(1+d)*pi, (1+d)*pi,(1-d)*pi,(1-d)*pi];
        zl = (1+d-0.016)*pi;
        rx = 1;
        ry = 1;
        rz = 1;

        z =  tanh((rl(1)-sqrt((x-xl(1)).^2./rx.^2+(y-yl(1)).^2./ry.^2+(z-zl).^2./rz.^2))./(sqrt(2)*epsilon)) ...
            +tanh((rl(2)-sqrt((x-xl(2)).^2./rx.^2+(y-yl(2)).^2./ry.^2+(z-zl).^2./rz.^2))./(sqrt(2)*epsilon)) ...
            +tanh((rl(3)-sqrt((x-xl(3)).^2./rx.^2+(y-yl(3)).^2./ry.^2+(z-zl).^2./rz.^2))./(sqrt(2)*epsilon)) ...
            +tanh((rl(4)-sqrt((x-xl(4)).^2./rx.^2+(y-yl(4)).^2./ry.^2+(z-zl).^2./rz.^2))./(sqrt(2)*epsilon)) + 3;
    end

    function z = initphi_b(x,y,z)
        rl = [0.8, 0.8,0.8, 0.8];
        d = 0.4;
        xl = [(1-d+0.016)*pi, (1+d-0.016)*pi,(1-d+0.016)*pi, (1+d-0.016)*pi];
        yl = [(1-d)*pi, (1-d)*pi,(1+d)*pi, (1+d)*pi];
        zl = (1-d+0.016)*pi;
        rx = 1;
        ry = 1;
        rz = 1;

        z =  tanh((rl(1)-sqrt((x-xl(1)).^2./rx.^2+(y-yl(1)).^2./ry.^2+(z-zl).^2./rz.^2))./(sqrt(2)*epsilon)) ...
            +tanh((rl(2)-sqrt((x-xl(2)).^2./rx.^2+(y-yl(2)).^2./ry.^2+(z-zl).^2./rz.^2))./(sqrt(2)*epsilon)) ...
            +tanh((rl(3)-sqrt((x-xl(3)).^2./rx.^2+(y-yl(3)).^2./ry.^2+(z-zl).^2./rz.^2))./(sqrt(2)*epsilon)) ...
            +tanh((rl(4)-sqrt((x-xl(4)).^2./rx.^2+(y-yl(4)).^2./ry.^2+(z-zl).^2./rz.^2))./(sqrt(2)*epsilon)) + 3;
    end
end