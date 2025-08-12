%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%                   Section 6.3                   %%%%%%%%%%%%%
%%%%%%%%%%%                    Figure 13                    %%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initializing
% --->
clear;
close all;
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
eeee = 2.0;
params.eeee = eeee;
params.vol = (nx*ny) * 10;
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
[dll,matH,coord_x,ir,irr,ird,Idx] = member_cant(nx,ny);       
%
nk = size(coord_x,1); num.node   = nk;
nd = size(matH,1);    num.degree = nd;
nm = size(matH,2);    num.member = nm;
%
if Flag.save == 1
    draw_cs_ini_cant(coord_x, irr, ones(nm,1), nx, ny);
    print('-depsc2', '-vector', filename.gs);
end
% <---
% Data of the structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load vector
% --->
ndt = 30;
% ndt_times = [];
mu4 = [0;-10];
mu5 = [10;-10];
sigma4 = [1,0;0,1];
sigma5 = [1,0;0,1];
%
vec_f = zeros(nd,ndt);
%
n4dt = 20;
n5dt = ndt-n4dt;
%
rng(1);
% external load forces only on the bottom-right node
vec_f(9:10, 1:n4dt) = mvnrnd(mu4,sigma4,n4dt).';
vec_f(9:10, n4dt+1:ndt) = mvnrnd(mu5, sigma5, n5dt).';
% <---
% Load vector
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --->
% Stiffness matrix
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
% <---
% Stiffness matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --->
% Compliance optimizations
coeff_q = zeros(nm,1);
for i=1:nm
    coeff_q(i) = sqrt(dll(i)/(2*eeee));
end
%
tau = 1.0;
nu = 859 / 10;
h = 30 / 10;
w_0 = ones(ndt,1)/ndt;
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --->
% Uniform kernel
optval_cls_uni = [];
for gamma_i=1:15
    gamma = 1 - 0.01*gamma_i;
    [opt_val_uni, ~] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu, matH, dll, params);
    optval_cl_uni = [1-gamma; opt_val_uni];
    optval_cls_uni = [optval_cls_uni, optval_cl_uni]
end
% save optval_confidencelevel_uni.mat optval_cls_uni
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --->
% Triangular kernel
optval_cls_tri = [];
for gamma_i=1:15
    gamma = 1 - 0.01*gamma_i;
    [opt_val_tri, ~] = solve_triangular_kernel_problem_34(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu, matH, dll, params);
    optval_cl_tri = [1-gamma; opt_val_tri];
    optval_cls_tri = [optval_cls_tri, optval_cl_tri]
end
% save optval_confidencelevel_tri.mat optval_cls_tri
% <---
% Compliance optimization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot figure
% --->
% load optval_confidencelevel_uni.mat
% load optval_confidencelevel_tri.mat
%
figure;
plot(optval_cls_uni(1,:), optval_cls_uni(2,:), 'diamond', 'MarkerSize',7, 'MarkerEdgeColor', 'b');
hold on;
plot(optval_cls_tri(1,:), optval_cls_tri(2,:), '+', 'MarkerSize',10, 'MarkerEdgeColor','r');
xlim([0, 0.155]);
ylim([655, 675]);
set(gca,'FontName','Times');
set(gca,'FontSize',14);
set(gcf,'renderer','painters');
xlabel('$1 - \gamma$', 'Interpreter', 'latex');
ylabel('optimal value (J)', 'Interpreter', 'latex');
legend({'Uniform kernel', 'Triangular kernel'}, 'Location', 'northeast');
hold off