%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%                   Section 6.3                   %%%%%%%%%%%%%
%%%%%%%%%%%                    Figure 14                    %%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initializing
% --->
clear;
close all;
%
tau_optvals_uni = [];
tau_optvals_tri = [];
%
nx = 5;
ny = 4;
%
Flag.save = 1;
% Flag.save = 0;
%
filename.std = strcat('x',num2str(nx),'_y',num2str(ny));
filename.gs  = strcat(filename.std, 'ground_structure');
filename.opt = strcat(filename.std, 'optimal');
filename.log = strcat(filename.std, '.log');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Some parameters
% --->
eeee = 2.0;                                                                 % ヤング率E
params.eeee = eeee;
params.vol = (nx*ny) * 10;                                                  % 外力fの設定
%
if Flag.save == 1
    delete(filename.log);
    diary( filename.log);
end
%
% <---
% Some parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Data of the structure
% --->
[dll,matH,coord_x,ir,irr,ird,Idx] = member_cant(nx,ny);                     % cantriver truss                  
%
nk = size(coord_x,1); num.node   = nk;                                      % nk: the number of nodes
nd = size(matH,1);    num.degree = nd;                                      % nd: the degrees of freedom of nodal displacements
nm = size(matH,2);    num.member = nm;                                      % nm: the number of members
%
if Flag.save == 1
    draw_cs_ini_cant(coord_x, irr, ones(nm,1), nx, ny);                     % depict the cantilever truss before optimization
    print('-depsc2', '-vector', filename.gs);
end
% <---
% Data of the structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load vector
% --->
%
mu4 = [0;-10];  sigma4 = [1,0;0,1];
mu5 = [10;-10]; sigma5 = [1,0;0,1];
%
ndt = 30;
vec_f = zeros(nd,ndt);
%
n4dt = 25;
n5dt = ndt-n4dt;
%
rng(1);
% external load forces only on the bottom-right node
vec_f(2*nx-1:2*nx, 1:n4dt) = mvnrnd(mu4,sigma4,n4dt).';
vec_f(2*nx-1:2*nx, n4dt+1:ndt) = mvnrnd(mu5, sigma5, n5dt).';
% <---
% Load vector
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Stiffness matrix
% --->
matG = zeros(nd,nm);
for i=1:nm
    matG(:,i) = sqrt(eeee / dll(i)) * matH(:,i);
end
matG = sparse(matG);
%
matKi = cell(1,nm);
for i=1:nm
    matKi{i} = matG(:,i) * matG(:,i)';
end
coeff_q = zeros(nm,1);
for i=1:nm
    coeff_q(i) = sqrt(dll(i)/(2*eeee));
end
% <---
% Stiffness matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initial setting for optimization
% --->
gamma = 0.95;
nu = 859 / 10;
h = 30 / 10;
w_0 = ones(ndt,1)/ndt;
% <---
% Initial setting for optimization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Uniform kernel
% --->
for tau=0:25
    [opt_val_uni, ~] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu, matH, dll, params);
    tau_optval_uni = [tau; opt_val_uni];
    tau_optvals_uni = [tau_optvals_uni, tau_optval_uni]
pause(10);
end
% save tau_optvals_uni.mat tau_optvals_uni
% <---
% Uniform kernel
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Triangular kernel
% --->
for tau=0:25
    [opt_val_tri, ~] = solve_triangular_kernel_problem_34(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu, matH, dll, params);
    tau_optval_tri = [tau; opt_val_tri];
    tau_optvals_tri = [tau_optvals_tri, tau_optval_tri]
    pause(10);
end
% save tau_optvals_tri.mat tau_optvals_tri
% <---
% Triangular kernel
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot the figure 14
% load tau_optvals_uni.mat
% load tau_optvals_tri.mat
ntau = size(tau_optvals_tri, 2);
% 
figure;
plot(tau_optvals_uni(1,1:ntau), tau_optvals_uni(2,1:ntau), 'diamond', 'MarkerSize',7, 'MarkerEdgeColor', 'b');
hold on;
plot(tau_optvals_tri(1,2:ntau), tau_optvals_tri(2,2:ntau), '+', 'MarkerSize',10, 'MarkerEdgeColor','r');
set(gca,'FontName','Times');
set(gca,'FontSize',14);
set(gcf,'renderer','painters');
xlabel('$\tau$', 'Interpreter', 'latex');
ylabel('optimal value (J)', 'Interpreter', 'latex');
legend({'Uniform kernel', 'Triangular kernel'}, 'Location', 'northwest');
hold off