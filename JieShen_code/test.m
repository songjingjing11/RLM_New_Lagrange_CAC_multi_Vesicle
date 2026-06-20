% clc 
% close all
% addpath(genpath('.'), '-begin');
% [a,b,n]=deal(rand*3,rand*11, 250);
% x_leg= legs(n);
% x_jac= jags(n,a,b);
% x_lag=glags(n,a);
% x_her= hegs(n);
% [P1,P2,P3,P4]=deal(zeros(n));
% for j=0:n
% P1(:,j+1)= japoly(j,a,b,x_jac);
% P2(:,j+1)=glapoly(j,a, x_lag);
% P3(:,j+1)= hepoly(j, x_her);
% P4(:,j+1)= lepoly(j, x_leg);
% end
% %% check zeros & rescalling V;
% figure(99),clf
% plot(P1(:,end),'ro:'), hold on
% plot(P2(:,end),'go:'), hold on
% plot(P3(:,end),'b*:'), hold on
% plot(P4(:,end),'bo:'), hold off





clc;
close all;
% addpath(genpath('.'), '-begin');  % 确保包含 Chebfun 路径

% 参数设置（Chebfun 的 Jacobi 多项式参数需满足 α, β > -1）
a = 1;       % Jacobi 参数 α (需 a > -1)
b = 1;      % Jacobi 参数 β (需 b > -1)
n = 250;          % 多项式阶数

% 计算各阶多项式值（Chebfun 内置多项式生成）
for j = 0:n
    % Jacobi 多项式 P_j^{(a,b)}(x)
    P_jac = chebfun.jacobi(j, a, b);
    x_jac = roots(P_jac);
    P1(:, j+1) = P_jac(x_jac);
    
    % 广义 Laguerre 多项式 L_j^{(a)}(x)
    P_lag = chebfun.lagpoly(j, a);
    x_lag = roots(P_lag);
    P2(:, j+1) = P_lag(x_lag);
    
    % Hermite 多项式 He_j(x)
    P_her = chebfun.hermpoly(j);
    x_her = roots(P_her);
    P3(:, j+1) = P_her(x_her);
end

% 绘制最高阶多项式在节点处的值
figure(100), clf
plot(P1(:, end), 'ro:', 'DisplayName', 'Jacobi'), hold on
plot(P2(:, end), 'go:', 'DisplayName', 'Laguerre')
plot(P3(:, end), 'bo:', 'DisplayName', 'Hermite'), hold off
legend show;
xlabel('节点索引');
ylabel('多项式值');
title('Chebfun: 最高阶正交多项式在节点处的值');



