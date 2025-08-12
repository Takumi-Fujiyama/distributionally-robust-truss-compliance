%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%                Section 6.2                 %%%%%%%%%%%%%%%
%%%%%%%%%%%%%%             Figure 5, 6, 7, 8             %%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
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
[dll,matH,coord_x,ir,irr,ird,Idx] = member(nx,ny);                      
%
nk = size(coord_x,1); num.node   = nk;
nd = size(matH,1);    num.degree = nd;
nm = size(matH,2);    num.member = nm;
%
% Plot Figure 5
if Flag.save == 1
    draw_cs_ini(coord_x, irr, ones(nm,1), nx, ny);
    print('-depsc2', '-vector', filename.gs);
end
%
% <---
% Data of the structure
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load vector
% --->
ndt = 50;
mu2 = [9;1];
mu3 = [-1;4];
sigma2 = [1,0;0,1.5];
sigma3 = [1,0;0,1.5];
vec_f = zeros(nd,ndt);
rng(8);
n2dt = 45;
n3dt = ndt - n2dt; 
%
applied_nodes = 55:56;
vec_f(applied_nodes, 1:n2dt) = mvnrnd(mu2,sigma2,n2dt).';
vec_f(applied_nodes, n2dt+1:ndt) = mvnrnd(mu3, sigma3, n3dt).';
%
plot_x_range = [-20, 120]; plot_y_range = [-30, 50];
%
plot_sample_figure_2dist(ndt, n2dt, vec_f, applied_nodes, mu2, mu3, plot_x_range, plot_y_range)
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
%
% <---
% Stiffness matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compliance optimizations
% --->
coeff_q = zeros(nm,1);
for i=1:nm
    coeff_q(i) = sqrt(dll(i)/(2*eeee));
end
%
tau = 0.3;
gamma = 0.95;
h = 30 / 10;
w_0 = ones(ndt,1)/ndt;
%
%%%%%%%%%% Calc Min Worst CVaR %%%%%%%%%%
% --->
% calculate minimum worst CVaR
[~, min_worst_CVaR, opt_x_min_worst_CVaR] = calc_min_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
draw_cs(coord_x, irr, opt_x_min_worst_CVaR);
% calculate maximum worst CVaR
[opt_val_max_worst_CVaR, max_worst_CVaR, opt_x_max_worst_CVaR] = calc_max_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
Pareto_front = [];
seq = ceil( min_worst_CVaR ) : 2.5 : floor( max_worst_CVaR );
for nu=seq
    [opt_val, opt_sol, comp_time] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu/10, matH, dll, params);
    draw_cs(coord_x, irr, opt_sol);
    Pareto_opt_point = [opt_val;nu];
    Pareto_front = [Pareto_front, Pareto_opt_point];
    % Pareto_opt_set = [Pareto_opt_set, opt_sol];
end
Pareto_front = [Pareto_front, [opt_val_max_worst_CVaR; max_worst_CVaR]];
% Pareto_opt_set = [Pareto_opt_set, opt_x_max_worst_CVaR];
draw_cs(coord_x, irr, opt_x_max_worst_CVaR);
%
%%%%%%%%%% Calc Min Worst CVaR %%%%%%%%%%
% --->
tau_seq = [0.3, 0.4, 0.5];
for tau=tau_seq
    % execute optimisation to obtain optimal solution
    % calculate minimum worst CVaR
    [opt_val_min_worst_CVaR, min_worst_CVaR, opt_x_min_worst_CVaR] = calc_min_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
    % calculate maximum worst CVaR
    [opt_val_max_worst_CVaR, max_worst_CVaR, opt_x_max_worst_CVaR] = calc_max_worst_CVaR_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params);
    Pareto_front = [];
    Pareto_opt_set = [];
    %
    step = 2.5;
    k1 = floor(min_worst_CVaR/step) + 1;
    k2 = ceil( max_worst_CVaR/step) - 1;
    if k1 <= k2
        seq = (k1:k2) * step;
        seq = round(seq, 4);
    else
        seq = [];
    end
    for nu=seq
        [opt_val, opt_sol, ~] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu/10, matH, dll, params);
        Pareto_opt_point = [opt_val;nu];
        Pareto_front = [Pareto_front, Pareto_opt_point];
        Pareto_opt_set = [Pareto_opt_set, opt_sol];
        fprintf('nu = %g\n', nu); 
    end
    %
    Pareto_front = [Pareto_front, [opt_val_max_worst_CVaR; max_worst_CVaR]];
    Pareto_opt_set = [Pareto_opt_set, opt_x_max_worst_CVaR];
    fname = sprintf('289-bar_truss_tau_%g.mat', tau);
    save(fname, 'Pareto_front');
end
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --->
% Plot Figure 7
data3 = load('289-bar_truss_tau_0.3.mat');  pf3 = data3.Pareto_front;
data4 = load('289-bar_truss_tau_0.4.mat');  pf4 = data4.Pareto_front;
data5 = load('289-bar_truss_tau_0.5.mat');  pf5 = data5.Pareto_front;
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