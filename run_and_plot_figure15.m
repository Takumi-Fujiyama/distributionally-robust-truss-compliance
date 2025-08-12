%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%                   Section 6.3                   %%%%%%%%%%%%%
%%%%%%%%%%%                    Figure 15                    %%%%%%%%%%%%%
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
eeee = 2.0; % Young's modele E
params.eeee = eeee;
params.vol = (nx*ny) * 10;
%
if Flag.save == 1
    delete(filename.log);
    diary( filename.log);
end
% <---
% Some parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Data of the structure
% --->
[dll,matH,coord_x,ir,irr,ird,Idx] = member_cant(nx,ny); % cantriver truss                  
%
nk = size(coord_x,1); num.node   = nk; % nk: the number of nodes
nd = size(matH,1);    num.degree = nd; % nd: the degrees of freedom of nodal displacements
nm = size(matH,2);    num.member = nm; % nm: the number of members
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
ndt_times_uni = [];
ndt_times_tri = [];
%
for ndt_i = 1:25
%
ndt = ndt_i*10;
%
mu4 = [0;-10];  sigma4 = [1,0;0,1];
mu5 = [10;-10]; sigma5 = [1,0;0,1];
%
vec_f = zeros(nd,ndt);
%
n4dt = 5;
n5dt = ndt-n4dt;
%
rng(1);
% external load forces only on the bottom-right node
vec_f(9:10, 1:n4dt) = mvnrnd(mu4,sigma4,n4dt).';
vec_f(9:10, n4dt+1:ndt) = mvnrnd(mu5, sigma5, n5dt).';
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
tau = 1.0;
gamma = 0.95;
nu = 10000;
h = 30 / 10;
w_0 = ones(ndt,1)/ndt;
% <---
% Initial setting for optimization
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Uniform kernel
% --->
[~, comp_time_uni] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu, matH, dll, params);
ndt_time_uni = [ndt; comp_time_uni];
ndt_times_uni = [ndt_times_uni, ndt_time_uni]
pause(60);
% <---
% Uniform kernel
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Triangular kernel
% --->
[~, comp_time_tri] = solve_triangular_kernel_problem_34(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu, matH, dll, params);
ndt_time_tri = [ndt; comp_time_tri];
ndt_times_tri = [ndt_times_tri, ndt_time_tri]
pause(60);
end
% save ndt_times_uni.mat ndt_times_uni
% save ndt_times_tri.mat ndt_times_tri
% <---
% Stiffness matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot figure
% --->
% load ndt_times_uni.mat
% load ndt_times_tri.mat
%
figure;
ni = size(ndt_times_uni, 2);
plot(ndt_times_uni(1,1:ni), ndt_times_uni(2,1:ni), 'diamond', 'MarkerSize',7, 'MarkerEdgeColor', 'b');
hold on;
plot(ndt_times_tri(1,1:ni), ndt_times_tri(2,1:ni), '+', 'MarkerSize',10, 'MarkerEdgeColor','r');
xlim([0, 270]);
set(gca,'FontName','Times');
set(gca,'FontSize',14);
set(gcf,'renderer','painters');
xlabel('$n$', 'Interpreter', 'latex');
ylabel('Time (s)', 'Interpreter', 'latex');
legend({'Uniform kernel', 'Triangular kernel'}, 'Location', 'northwest');
hold off