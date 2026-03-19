function sets = make_sets(tau_hat, fd_hat, CF, CT)
%MAKE_SETS Step 7: store S_tau and S_fd as intervals [low, high] per path.
sets.S_tau = [tau_hat - 0.5*CF(:), tau_hat + 0.5*CF(:)];
sets.S_fd  = [fd_hat  - 0.5*CT(:), fd_hat  + 0.5*CT(:)];
end
