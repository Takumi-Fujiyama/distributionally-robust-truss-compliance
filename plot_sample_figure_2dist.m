function [] = plot_sample_figure_2dist(ndt, n1dt, vec_f, range, mu1, mu2, xlim_range, ylim_range)
% Calc mean and variance-covariance matrix
% --->
close all;

mu1_plot = mu1 * 10;
mu2_plot = mu2 * 10;
plot_f = vec_f * 10;

s_mean4 = mean(plot_f(range, 1:n1dt), 2)
s_mean5 = mean(plot_f(range, n1dt+1:ndt), 2)
s_vcm4 = cov(plot_f(range, 1:n1dt)')
s_vcm5 = cov(plot_f(range, n1dt+1:ndt)')
% <---
% Calc mean and variance-covariance matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot Figure of Samples
% --->
figure;
scatter(mu1_plot(1,1), mu1_plot(2,1), 50, 'square', 'k', 'filled');
hold on;
scatter(mu2_plot(1,1), mu2_plot(2,1), 50, '^', 'k', 'filled');
plot(plot_f(range(1),1:n1dt), plot_f(range(2),1:n1dt), 'o', 'MarkerSize', 7, 'MarkerEdgeColor', 'b');
plot(plot_f(range(1),n1dt+1:ndt), plot_f(range(2),n1dt+1:ndt), 'x', 'MarkerSize',10, 'MarkerEdgeColor','r');
xlim(xlim_range);  % xlim([-30, 120]);
ylim(ylim_range);  % ylim([-130, 10]); 
plot([0 0], ylim+[-15 15], ':k');
plot(xlim+[-10 20], [0 0], ':k')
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