function [N, dN] = shapefunc2DLobatto(xi,eta,xn)
%
xi = xi(:); eta = eta(:); xn = xn(:);
n = length(xn);
Lx = ones(length(xi),n); Ly = Lx;
Dx = zeros(length(xi),n); Dy = Dx;
for i = 1:n
    for j = 1:n
        if j ~= i
            Lx(:,i) = Lx(:,i).*(xi-xn(j))/(xn(i)-xn(j));
            Ly(:,i) = Ly(:,i).*(eta-xn(j))/(xn(i)-xn(j));
            px = ones(length(xi),1)/(xn(i)-xn(j));
            py = px;
            for k = 1:n
                if k ~= i && k ~= j
                    px = px.*(xi-xn(k))/(xn(i)-xn(k));
                    py = py.*(eta-xn(k))/(xn(i)-xn(k));
                end
            end
            Dx(:,i) = Dx(:,i)+px;
            Dy(:,i) = Dy(:,i)+py;
        end
    end
end
N = zeros(length(xi),n*n);
dN = zeros(2,n*n,length(xi));
for j = 1:n
    for i = 1:n
        ind = (j-1)*n+i;
        N(:,ind) = Lx(:,i).*Ly(:,j);
        dN(1,ind,:) = Dx(:,i).*Ly(:,j);
        dN(2,ind,:) = Lx(:,i).*Dy(:,j);
    end
end
