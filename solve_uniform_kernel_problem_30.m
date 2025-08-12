function [opt_val, opt_sol, comp_time] = solve_uniform_kernel_problem_30(nm, ndt, vec_f, w_0, tau, h, coeff_q, gamma, nu, matH, dll, params)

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
    variable opt_cq(ndt,1)
    variable opt_s(ndt,1)

    minimize( sum(w_0.*((tau-1)*opt_lambda2 + opt_eta2 + opt_z2)) )
    subject to
        for i=1:ndt
          opt_z2(i) + opt_lambda2 >= norm([opt_z2(i) - opt_lambda2; opt_y2(i)]);           % 1
          opt_y2(i) >= opt_iota2(i) + 2*opt_lambda2;                                       % 2
          opt_iota2(i) >= 2*sum(opt_b(:,i)) - opt_eta2;                                    % 3
          opt_z1(i) + opt_lambda1 >= norm([opt_z1(i) - opt_lambda1; opt_y1(i)]);           % 5
          opt_y1(i) >= opt_iota1(i) + 2*opt_lambda1;                                       % 6
          opt_iota1(i) >= opt_ca(i) + opt_s(i) - opt_eta1;                                 % 7
          opt_s(i) + h >= norm([opt_s(i) - h; opt_cq(i)]);                                 % 8
          opt_ca(i) + opt_cq(i) >= 2*sum(opt_b(:,i)) - opt_alpha + h;                      % 9
          for k=1:nm
            {coeff_q(k) * opt_q(k,i), opt_b(k,i), opt_x(k)} == rotated_lorentz(1);         % 10
          end
        end
        (tau-1) * opt_lambda1 + opt_eta1 + sum(w_0.*opt_z1) <= (1-gamma)*(nu-opt_alpha);   % 4
        matH * opt_q == vec_f;                                                             % 11
        dll' * opt_x <= params.vol;                                                        % 12
        opt_y1 >= 0;                                                                       % 15
        opt_y2 >= 0;                                                                       % 16
        opt_cq >= 0;                                                                       % 17
        opt_cq <= 2*h;                                                                     % 17
        opt_ca >= 0;                                                                       % 18
cvx_end
opt_val = sum( w_0.*((tau-1)*opt_lambda2 + opt_eta2 + opt_z2) )*10;
opt_sol = opt_x;
comp_time = cvx_cputime;
