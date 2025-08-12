function [] = plot_sample_figure_1dist(ndt, vec_f, range, mu, xlim_range, ylim_range)
% Calc mean and variance-covariance matrix
% --->
close all;

mu_plot = mu * 10;
plot_f = vec_f * 10;

s_mean = mean(plot_f(range, 1:ndt), 2)
s_vcm = cov(plot_f(range, 1:ndt)')
% <---
% Calc mean and variance-covariance matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot Figure of Samples
% --->
figure;
scatter(mu_plot(1,1), mu_plot(2,1), 50, 'square', 'k', 'filled');
hold on;
% scatter(mu2_plot(1,1), mu2_plot(2,1), 50, '^', 'k', 'filled');
plot(plot_f(range(1),1:ndt), plot_f(range(2),1:ndt), 'o', 'MarkerSize', 7, 'MarkerEdgeColor', 'b');
% plot(plot_f(range(1),n1dt+1:ndt), plot_f(range(2),n1dt+1:ndt), 'x', 'MarkerSize',10, 'MarkerEdgeColor','r');
xlim(xlim_range);
ylim(ylim_range); 
% plot([0 0], ylim+[-15 15], ':k');
% plot(xlim+[-10 20], [0 0], ':k')
set(gca,'FontName','Times');
set(gca,'FontSize',14);
set(gcf,'renderer','painters');
axis equal;
xlabel('$f_1$ (kN)', 'Interpreter', 'latex');
ylabel('$f_2$ (kN)', 'Interpreter', 'latex');
hold off
% <---
% Plot Figures of the Samples
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%