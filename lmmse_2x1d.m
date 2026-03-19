function H_hat = lmmse_2x1d(Hp_ls, W_F, W_T)
%LMMSE_2X1D Apply Step 6 filters: H_hat = W_F * Hp_ls * W_T^T (non-conjugate).
H_hat = W_F * Hp_ls * (W_T.');  % IMPORTANT: .', not '
end
