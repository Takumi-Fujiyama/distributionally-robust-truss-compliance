%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%                   Section 6.1                   %%%%%%%%%%%%%
%%%%%%%%%%%                 Figure 1, 2, 3, 4               %%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear;
close all;
%
nx = 1;    
ny = 1;    
%
% Flag.save = 1;
Flag.save = 0;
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
% Data structure
% --->
[dll,matH,coord_x,ir,irr,ird,Idx] = member_sp(nx,ny);                      
%
nk = size(coord_x,1); num.node   = nk;
nd = size(matH,1);    num.degree = nd;
nm = size(matH,2);    num.member = nm;
%
if Flag.save == 1
    draw_cs_ini_sp(coord_x, irr, ones(nm,1), nx, ny);
    print('-depsc2', '-vector', filename.gs);
end
%
% <---
% Data structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load vector
% --->
ndt = 50;
mu = [10;0];
sigma = [1.5,0.5;0.5,1.5];
vec_f = zeros(nd,ndt);
%
rng(1);
applied_nodes = 1:2;
vec_f(applied_nodes, 1:ndt) = mvnrnd(mu,sigma,ndt).';
%
plot_x_range = [60, 140]; plot_y_range = [-30, 30];
plot_sample_figure_1dist(ndt, vec_f, applied_nodes, mu, plot_x_range, plot_y_range)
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
% Compliance optimization
% --->
coeff_q = zeros(nm,1);
for i=1:nm
    coeff_q(i) = sqrt(dll(i)/(2*eeee));
end
%
tau = 0.3;
gamma = 0.95;
h = 10 / 10;
w_0 = ones(ndt,1)/ndt;
%
% execute optimisation to obtain optimal solution
% calculate minimum worst CVaR
[opt_val_min_worst_CVaR, min_worst_CVaR, opt_x_min_worst_CVaR] = calc_min_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
% calculate maximum worst CVaR
[opt_val_max_worst_CVaR, max_worst_CVaR, opt_x_max_worst_CVaR] = calc_max_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
Pareto_front = []; Pareto_opt_set = [];
%
seq = ceil( min_worst_CVaR ) : 0.5 : floor( max_worst_CVaR );
for nu=seq
    [opt_val, opt_sol, ~] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu/10, matH, dll, params);
    Pareto_opt_point = [opt_val;nu];
    Pareto_front = [Pareto_front, Pareto_opt_point];
    Pareto_opt_set = [Pareto_opt_set, opt_sol];
end
%
Pareto_front = [Pareto_front, [opt_val_max_worst_CVaR; max_worst_CVaR]];
Pareto_opt_set = [Pareto_opt_set, opt_x_max_worst_CVaR];
%
% <---
% Compliance optimization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot Optimized Truss Structure
% --->
%%%%% Plot Figure 3a 
% 
figure;
scatter(Pareto_front(2,:), Pareto_front(1,:), [], Pareto_front(2,:), 'filled')
xlim([153.5, 162]);
ylim([90, 96]);
set(gca,'FontName','Times');
set(gca,'FontSize',14);
set(gcf,'renderer','painters');
axis equal;
xlabel('Worst CVaR (J)', 'Interpreter', 'latex');
ylabel('Worst expected value (J)', 'Interpreter', 'latex');
%
%%%%% Plot Figure 3b 
figure;
scatter(Pareto_opt_set(1,:), Pareto_opt_set(2,:), [], Pareto_front(2,:), 'filled')
xlim([7.4, 8.05]);
ylim([1.3, 1.9]);
set(gca,'FontName','Times');
set(gca,'FontSize',14);
set(gcf,'renderer','painters');
axis equal;
xlabel('$x^*_1$ (cm$^2$)', 'Interpreter', 'latex');
ylabel('$x^*_2$ (cm$^2$)', 'Interpreter', 'latex');
% <---
% Plot Optimized Truss Structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tau_seq = [0.3, 0.4, 0.5];
for tau=tau_seq
    % execute optimisation to obtain optimal solution
    % calculate minimum worst CVaR
    [opt_val_min_worst_CVaR, min_worst_CVaR, opt_x_min_worst_CVaR] = calc_min_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
    % calculate maximum worst CVaR
    [opt_val_max_worst_CVaR, max_worst_CVaR, opt_x_max_worst_CVaR] = calc_max_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
    Pareto_front = []; Pareto_opt_set = [];
    %
    seq = ceil( min_worst_CVaR ) : 0.5 : floor( max_worst_CVaR );
    for nu=seq
        [opt_val, opt_sol, ~] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu/10, matH, dll, params);
        Pareto_opt_point = [opt_val;nu];
        Pareto_front = [Pareto_front, Pareto_opt_point];
        Pareto_opt_set = [Pareto_opt_set, opt_sol];
    end
    %
    Pareto_front = [Pareto_front, [opt_val_max_worst_CVaR; max_worst_CVaR]];
    Pareto_opt_set = [Pareto_opt_set, opt_x_max_worst_CVaR];
    fname = sprintf('2-bar_truss_tau_%g.mat', tau);
    % save(fname, 'Pareto_front');
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --->
% Plot Figure 4
data3 = load('2-bar_truss_tau_0.3.mat');  pf3 = data3.Pareto_front;
data4 = load('2-bar_truss_tau_0.4.mat');  pf4 = data4.Pareto_front;
data5 = load('2-bar_truss_tau_0.5.mat');  pf5 = data5.Pareto_front;
%
figure;
plot(pf3(2,:), pf3(1,:), 'o', ...
     'MarkerSize',5,'MarkerFaceColor','#0072BD','MarkerEdgeColor','#0072BD'); hold on
plot(pf4(2,:), pf4(1,:), 's', ...
     'MarkerSize',5,'MarkerFaceColor','#D95319','MarkerEdgeColor','#D95319');
plot(pf5(2,:), pf5(1,:), 'v', ...
     'MarkerSize',5,'MarkerFaceColor','#EDB120','MarkerEdgeColor','#EDB120');
%
xlim([min(pf3(2,:))-2, max(pf3(2,:))+2]);
ylim([min(pf3(1,:))-2, max(pf5(1,:))+2]);
set(gca,'FontName','Times','FontSize',14);
set(gcf,'renderer','painters'); axis equal
xlabel('Worst CVaR (J)','Interpreter','latex');
ylabel('Worst expected value (J)','Interpreter','latex');
legend({'\tau = 0.3','\tau = 0.4','\tau = 0.5'},'Location','northeast');
hold off