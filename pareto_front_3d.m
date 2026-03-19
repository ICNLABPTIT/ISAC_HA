function is_front = pareto_front_3d(x1, x2, x3)
%PARETO_FRONT_3D Compute Pareto front (minimize all objectives).
% is_front(i)=true if point i is NOT dominated by any other point.
% Dominated definition: j dominates i if all <= and at least one <.
x1 = x1(:); x2 = x2(:); x3 = x3(:);
n = numel(x1);
is_front = true(n,1);
for i = 1:n
    for j = 1:n
        if i==j, continue; end
        if (x1(j) <= x1(i)) && (x2(j) <= x2(i)) && (x3(j) <= x3(i)) && ...
           ((x1(j) < x1(i)) || (x2(j) < x2(i)) || (x3(j) < x3(i)))
            is_front(i) = false;
            break;
        end
    end
end
end
