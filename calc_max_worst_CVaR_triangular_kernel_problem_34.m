function [opt_val, CVaR, opt_x_max_worst_CVaR] = calc_max_worst_CVaR_triangular_kernel_problem_34(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, matH, dll, params)
nu = 9999;

cvx_begin quiet
    cvx_solver mosek

    variable opt_x(nm,1)
    variable opt_b(nm,ndt)
    variable opt_q(nm,ndt)
    variable opt_alpha
    variable opt_lambda1
    variable opt_lambda2
    variable opt_eta1
    variable opt_eta2
    variable opt_iota1(ndt,1)     
    variable opt_iota2(ndt,1)
    variable opt_y1(ndt,1)
    variable opt_y2(ndt,1)
    variable opt_z1(ndt,1)
    variable opt_z2(ndt,1)
    variable opt_ca(ndt,1)
    variable opt_c_c1(ndt,1)
    variable opt_c_c2(ndt,1)
    variable opt_s1(ndt,1)
    variable opt_s2(ndt,1)
    variable opt_s3(ndt,1)
    variable opt_r1(ndt,1)
    variable opt_r2(ndt,1)

    minimize( (tau-1)*opt_lambda2 + opt_eta2 + sum(w_0.*opt_z2) )
    subject to
         for i=1:ndt
           opt_z2(i) + opt_lambda2 >= norm([opt_z2(i) - opt_lambda2; opt_y2(i)]);                            % 1
           opt_y2(i) >= opt_iota2(i) + 2*opt_lambda2;                                                        % 2
           opt_iota2(i) >= 2*sum(opt_b(:,i)) - opt_eta2;                                                     % 3
           (tau-1) * opt_lambda1 + opt_eta1 + sum(w_0.*opt_z1) <= (1-gamma)*(nu-opt_alpha);                  % 4
           opt_z1(i) + opt_lambda1 >= norm([opt_z1(i) - opt_lambda1; opt_y1(i)]);                            % 5
           opt_y1(i) >= opt_iota1(i) + 2*opt_lambda1;                                                        % 6
           opt_iota1(i) >= opt_ca(i) + (opt_s1(i) + opt_s2(i))/(6*h^2) + opt_s3(i) - opt_eta1;               % 7
           opt_s1(i) + opt_c_c1(i) >= norm([opt_s1(i) - opt_c_c1(i); 2*opt_r1(i)]);                          % 8
           opt_r1(i) + 1/4 >= norm([opt_r1(i) - 1/4; opt_c_c1(i)]);                                          % 9
           opt_s2(i) + opt_c_c2(i) >= norm([opt_s2(i) - opt_c_c2(i); 2*opt_r2(i)]);                          % 10
           opt_r2(i) + 1/4 >= norm([opt_r2(i) - 1/4; opt_c_c2(i)]);                                          % 11
           opt_s3(i) + opt_c_c2(i) >= (5*h)/6;                                                               % 12
           opt_ca(i) + opt_c_c1(i) - opt_c_c2(i) >= 2*sum(opt_b(:,i)) - opt_alpha;                           % 13
           for k=1:nm
             {coeff_q(k) * opt_q(k,i), opt_b(k,i), opt_x(k)} == rotated_lorentz(1);                          % 14
           end
         end
         matH * opt_q == vec_f;                                                                              % 15
         dll' * opt_x <= params.vol;                                                                         % 体積制約
         opt_y1 >= 0;
         opt_y2 >= 0;
         opt_ca >= 0;
         opt_c_c1 >= 0;
         opt_c_c1 <= h;
         opt_c_c2 >= 0;
         opt_c_c2 <= h;
cvx_end
opt_val = ( (tau-1)*opt_lambda2 + opt_eta2 + sum(w_0.*opt_z2) ) * 10;

% cvx_begin quiet
%     cvx_solver mosek
% 
%     variable opt_b(nm,ndt)
%     variable opt_q(nm,ndt)
%     variable opt_alpha
%     variable opt_lambda1
%     variable opt_lambda2
%     variable opt_eta1
%     variable opt_eta2
%     variable opt_iota1(ndt,1)     
%     variable opt_iota2(ndt,1)
%     variable opt_y1(ndt,1)
%     variable opt_y2(ndt,1)
%     variable opt_z1(ndt,1)
%     variable opt_z2(ndt,1)
%     variable opt_ca(ndt,1)
%     variable opt_c_c1(ndt,1)
%     variable opt_c_c2(ndt,1)
%     variable opt_s1(ndt,1)
%     variable opt_s2(ndt,1)
%     variable opt_s3(ndt,1)
%     variable opt_r1(ndt,1)
%     variable opt_r2(ndt,1)
% 
%     minimize( opt_alpha + (1-gamma)*((tau-1) * opt_lambda1 + opt_eta1 + sum(w_0.*opt_z1)) )
%     subject to
%          for i=1:ndt
%            opt_z2(i) + opt_lambda2 >= norm([opt_z2(i) - opt_lambda2; opt_y2(i)]);                            % 1
%            opt_y2(i) >= opt_iota2(i) + 2*opt_lambda2;                                                        % 2
%            opt_iota2(i) >= 2*sum(opt_b(:,i)) - opt_eta2;                                                     % 3
%            opt_z1(i) + opt_lambda1 >= norm([opt_z1(i) - opt_lambda1; opt_y1(i)]);                            % 5
%            opt_y1(i) >= opt_iota1(i) + 2*opt_lambda1;                                                        % 6
%            opt_iota1(i) >= opt_ca(i) + (opt_s1(i) + opt_s2(i))/(6*h^2) + opt_s3(i) - opt_eta1;               % 7
%            opt_s1(i) + opt_c_c1(i) >= norm([opt_s1(i) - opt_c_c1(i); 2*opt_r1(i)]);                          % 8
%            opt_r1(i) + 1/4 >= norm([opt_r1(i) - 1/4; opt_c_c1(i)]);                                          % 9
%            opt_s2(i) + opt_c_c2(i) >= norm([opt_s2(i) - opt_c_c2(i); 2*opt_r2(i)]);                          % 10
%            opt_r2(i) + 1/4 >= norm([opt_r2(i) - 1/4; opt_c_c2(i)]);                                          % 11
%            opt_s3(i) + opt_c_c2(i) >= (5*h)/6;                                                               % 12
%            opt_ca(i) + opt_c_c1(i) - opt_c_c2(i) >= 2*sum(opt_b(:,i)) - opt_alpha;                           % 13
%            for k=1:nm
%              {coeff_q(k) * opt_q(k,i), opt_b(k,i), opt_x(k)} == rotated_lorentz(1);                          % 14
%            end
%          end
%          (tau-1) * opt_lambda1 + opt_eta1 + sum(w_0.*opt_z1) <= (1-gamma)*(nu-opt_alpha);                    % 4
%          matH * opt_q == vec_f;                                                                              % 15
%          dll' * opt_x <= params.vol;                                                                         % 16
%          opt_y1 >= 0;
%          opt_y2 >= 0;
%          opt_ca >= 0;
%          opt_c_c1 >= 0;
%          opt_c_c1 <= h;
%          opt_c_c2 >= 0;
%          opt_c_c2 <= h;
% cvx_end
CVaR = ( opt_alpha + (1-gamma)*((tau-1) * opt_lambda1 + opt_eta1 + sum(w_0.*opt_z1)) ) * 10;
opt_x_max_worst_CVaR = opt_x;