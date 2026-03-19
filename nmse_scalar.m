function v = nmse_scalar(H_hat, H_true)
%NMSE_SCALAR Frobenius NMSE.
v = sum(abs(H_hat(:)-H_true(:)).^2) / sum(abs(H_true(:)).^2);
end
