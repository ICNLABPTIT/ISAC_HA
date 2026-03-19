function flag = need_update(tau_hat, fd_hat, prev_sets)
%NEED_UPDATE Step 7: update if any estimate falls outside previous S_tau/S_fd.
if isempty(prev_sets)
    flag = true; return;
end

S_tau = prev_sets.S_tau;
S_fd  = prev_sets.S_fd;

flag = false;
for i = 1:numel(tau_hat)
    t = tau_hat(i);
    in = any(t >= S_tau(:,1) & t <= S_tau(:,2));
    if ~in, flag = true; return; end
end
for i = 1:numel(fd_hat)
    f = fd_hat(i);
    in = any(f >= S_fd(:,1) & f <= S_fd(:,2));
    if ~in, flag = true; return; end
end

end
