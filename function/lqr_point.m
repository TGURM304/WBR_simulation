% 固定 K 直接用静态参数，网格与单点复核使用一维拟合值。
L = [h_l;h_r];
if use_static_geometry
    lw = [l_w_l_val;l_w_r_val];
    lb = [l_b_l_val;l_b_r_val];
    Il = [I_l_l_val;I_l_r_val];
else
    lw = polyval(p_lw,L);
    lb = polyval(p_lb,L);
    Il = polyval(p_Ileg,L);
end
[X_eq_k,U_eq_k] = solve_trim(L,lw,lb,[m_l_l_val;m_l_r_val],m_b_val,x_c_val,g_val);
args_k = [g_val,R_w_val,R_l_val,L.',lw.',lb.',l_c_val,phi_c_val, ...
          m_w_val,m_l_l_val,m_l_r_val,m_b_val,I_w_val,Il.',I_b_val,I_zz_val,X_eq_k(5)];
[A_orig_num,B_u_num,B_x_num,B_offset_num,T_acc_num] = model_at(args_k);
residual_k = B_u_num*U_eq_k + B_offset_num;
assert(isreal(A_orig_num) && norm(residual_k,inf)<1e-8,'配平残差过大或几何参数无效');
acc_k = T_acc_num * (A_orig_num \ [B_x_num B_u_num]);
A_k = zeros(10);
B_k = zeros(10,4);
A_k(1:2:end,2:2:end) = eye(5);
A_k(2:2:end,[5 7 9]) = acc_k(:,1:3);
B_k(2:2:end,:) = acc_k(:,4:7);
% 零阶保持离散化，增广矩阵指数同时给出 Ad、Bd
E_k = expm([A_k B_k; zeros(4,14)]*Ts_val);
A_d_k = E_k(1:10,1:10);
B_d_k = E_k(1:10,11:14);
[K_k,P_k] = dlqr(A_d_k,B_d_k,Q,R);
% 固件以绝对状态和相对配平的指令工作，保留四路偏置表。
U_d_k = U_eq_k + K_k*X_eq_k;
