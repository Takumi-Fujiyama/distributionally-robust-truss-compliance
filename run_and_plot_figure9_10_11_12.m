%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%                   Section 6.3                   %%%%%%%%%%%%%
%%%%%%%%%%%               Figure 9, 10, 11, 12              %%%%%%%%%%%%%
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
%
% <---
% Data of the structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load vector
% --->
ndt = 30;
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
applied_nodes = 9:10;
vec_f(applied_nodes, 1:n4dt) = mvnrnd(mu4,sigma4,n4dt).';
vec_f(applied_nodes, n4dt+1:ndt) = mvnrnd(mu5, sigma5, n5dt).';
%
plot_x_range = [-30, 120];
plot_y_range = [-130, 10];
plot_sample_figure_2dist(ndt, n4dt, vec_f, applied_nodes, mu4, mu5, plot_x_range, plot_y_range)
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
% <---
% Stiffness matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compliance optimizations figure 11
% --->
coeff_q = zeros(nm,1);
for i=1:nm
    coeff_q(i) = sqrt(dll(i)/(2*eeee));
end
%
tau = 1.0;
gamma = 0.95;
h = 30 / 10;
w_0 = ones(ndt,1)/ndt;
%
[opt_val_min_worst_CVaR_uni, min_worst_CVaR_uni, opt_x_min_worst_CVaR_uni] = calc_min_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
Pareto_opt_set_uni = [opt_x_min_worst_CVaR_uni];
draw_cs(coord_x, irr, opt_x_min_worst_CVaR_uni)
[opt_val_max_worst_CVaR_uni, max_worst_CVaR_uni, opt_x_max_worst_CVaR_uni] = calc_max_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
%
Pareto_front = [];
seq = ceil( min_worst_CVaR_uni ) : 2.5 : floor( max_worst_CVaR_uni );
for nu=seq
    [opt_val, opt_sol, comp_time] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu/10, matH, dll, params);
    draw_cs(coord_x, irr, opt_sol);
    Pareto_opt_point = [opt_val;nu];
    Pareto_front = [Pareto_front, Pareto_opt_point];
    Pareto_opt_set_uni = [Pareto_opt_set_uni, opt_sol];
end
Pareto_front = [Pareto_front, [opt_val_max_worst_CVaR_uni; max_worst_CVaR_uni]];
Pareto_opt_set_uni = [Pareto_opt_set_uni, opt_x_max_worst_CVaR_uni];
draw_cs(coord_x, irr, opt_x_max_worst_CVaR_uni);
% <---
% Compliance optimizations figure 11
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compliance optimizations figure 12
% --->
[opt_val_min_worst_CVaR_tri, min_worst_CVaR_tri, opt_x_min_worst_CVaR_tri] = calc_min_worst_CVaR_triangular_kernel_problem_34(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
Pareto_opt_set_tri = [opt_x_min_worst_CVaR_tri];
draw_cs(coord_x, irr, opt_x_min_worst_CVaR_tri);
[opt_val_max_worst_CVaR_tri, max_worst_CVaR_tri, opt_x_max_worst_CVaR_tri] = calc_max_worst_CVaR_triangular_kernel_problem_34(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
Pareto_front = [opt_val_min_worst_CVaR_tri; min_worst_CVaR_tri];
seq = ceil( min_worst_CVaR_tri ) : 2.5 : floor( max_worst_CVaR_tri );
for nu=seq
    [opt_val, opt_sol, comp_time] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu/10, matH, dll, params);
    draw_cs(coord_x, irr, opt_sol);
    Pareto_opt_point = [opt_val;nu];
    Pareto_front = [Pareto_front, Pareto_opt_point];
    Pareto_opt_set_tri = [Pareto_opt_set_tri, opt_sol];
end
Pareto_front = [Pareto_front, [opt_val_max_worst_CVaR_tri; max_worst_CVaR_tri]];
Pareto_opt_set_tri = [Pareto_opt_set_tri, opt_x_max_worst_CVaR_tri];
draw_cs(coord_x, irr, opt_x_max_worst_CVaR_tri);
% save Pareto_solutions_tri.mat Pareto_solutions_tri