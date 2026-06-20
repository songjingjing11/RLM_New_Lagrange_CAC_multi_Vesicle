function [d2y, dy, y] = lepolym123(n, x)
[dy, y] = lepolym(n, x); tmp = 0:n;
x = reshape(x, 1, length(x));
d2y =  (2*repmat(x, n+1, 1).*dy - diag(tmp.*(tmp+1))*y)./repmat((1-x.^2), n+1, 1);
if x(1) == -1
    d2y(:, 1) = (-1).^tmp.*(tmp-1).*tmp.*(tmp+1).*(tmp+2)/8;
end
if x(end) == 1
    d2y(:, end) = (tmp-1).*tmp.*(tmp+1).*(tmp+2)/8;
end
end