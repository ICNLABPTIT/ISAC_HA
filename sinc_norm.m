function y = sinc_norm(x)
%SINC_NORM Normalized sinc: sin(pi x)/(pi x), with sinc_norm(0)=1.
y = ones(size(x));
nz = abs(x) > 1e-12;
y(nz) = sin(pi*x(nz))./(pi*x(nz));
end
