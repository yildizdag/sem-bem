function result = integratedPlateFSI(FileName,showPlots,N,modeNum,stSeq)
base = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(base,'..','sem_core'));
FileName = char(FileName);
if isempty(fileparts(FileName)), FileName = fullfile(base,'geometry',FileName); end
% iga2Dmesh leaves its input files open. Release only those handles.
before = openedFiles();
p = iga2Dmesh(FileName,10,1);
for fid = reshape(setdiff(openedFiles(),before),1,[]), fclose(fid); end
if showPlots
    figure; iga2DmeshPlotNURBS(p); axis off
end
m = plateTankMesh(p,N,1,2:10,5,1);
m.t = 0.01;
m.stSeq = stSeq;
m.ET = 3;
m.form = 1;
m.non = size(m.nodes,1);
m.dof = 5*m.non;
m.matProp = get_material_property('rectComposite');
[K,M] = global2D(m);
% Clamp all four outer edges. Interior edge segments occur twice.
grid = reshape(1:N^2,N,N);
sides = [grid(:,1),grid(:,end),grid(1,:)',grid(end,:)'];
nodes = m.conn(:,5:5:end)/5;
edges = reshape(nodes(:,sides(:)),m.nel,N,4);
edges = reshape(permute(edges,[1 3 2]),[],N);
[~,~,id] = unique(sort(edges,2),'rows');
counts = accumarray(id,1);
boundary = unique(edges(counts(id)==1,:));
fixed = 5*boundary-(0:4);
active = setdiff(1:m.dof,fixed(:));
K = K(active,active); M = M(active,active);
modeNum = min(modeNum,numel(active));
[V,D] = eigs(K,M,modeNum,'sm');
[m.freq,loc] = sort(sqrt(diag(D)));
m.freqHz = m.freq/(2*pi);
V = V(:,loc);
m.uModes = zeros(m.dof,modeNum);
m.uModes(active,:) = V./sqrt(diag(V'*M*V))';
result = m;
result.dryResidual = norm(K*V-M*V.*(m.freq.^2)','fro')/norm(K*V,'fro');
fprintf('%s  %d SEM / %d BEM nodes, dry %.6f Hz\n',FileName,m.non,size(m.nodesBEM,1),m.freqHz(1));
b = zeros(size(m.nodesBEM,1),modeNum);
wet = find(m.semNodeBEM);
b(wet,:) = m.uModes(5*m.semNodeBEM(wet)-2,:);
[L,rhs] = tankOperators(m,b);
phi = L\rhs;
result.fluidResidual = norm(L*phi-rhs,'fro')/norm(rhs,'fro');
% Integrate pressure work only on the flexible patch.
[x,w] = gaussQuad2d(N,N);
[S,dS] = shapefunc2DLobatto(x(:,1),x(:,2),lobat(N));
a = zeros(modeNum);
for el = 1:p.nel{2}
    conn = m.connBEM(el,:);
    J = areaVectors(dS,m.nodesBEM(conn,:));
    a = a + (S*phi(conn,:))'*((1000*w.*vecnorm(J,2,2)).*(S*b(conn,:)));
end
c = diag(m.freq.^2);
mass = eye(modeNum)+a;
[V,D] = eig(c,mass);
[lambda,order] = sort(diag(D),'ComparisonMethod','real');
result.wetV = V(:,order);
result.wfreq2 = sqrt(lambda)/(2*pi);
result.addedMass = a;
result.wetResidual = norm(c*V-mass*V*D,'fro')/norm(c*V,'fro');
fprintf('Wet %.6f Hz, residuals %.2g %.2g %.2g\n',result.wfreq2(1), ...
    result.dryResidual,result.fluidResidual,result.wetResidual);
if showPlots
    n = min(8,modeNum);
    plotModeShapes(m,n);
    m.uModes = real(m.uModes*result.wetV(:,1:n));
    m.freqHz = real(result.wfreq2(1:n));
    plotModeShapes(m,n);
end
end

function J = areaVectors(dS,xyz)
du = reshape(dS(1,:,:),size(xyz,1),[])' * xyz;
dv = reshape(dS(2,:,:),size(xyz,1),[])' * xyz;
J = cross(du,dv,2);
end

function [L,rhs] = tankOperators(m,b)
% Same distance rules as main_compPlateFSIwallLobatto, batched by panel.
xiBEM = lobat(m.N);
[Ncenter,~] = shapefunc2DLobatto(0,0,xiBEM);
% Adaptive quadrature (dist/element diagonal).
quadOrder = [4 6 8 10 12];
distRatio = [3 2 1 0.5];
Nquad = cell(1,5); dNquad = cell(1,5); wquad = cell(1,5);
for q = 1:5
    [xq,wquad{q},~] = gaussQuad2d(quadOrder(q),quadOrder(q));
    [Nquad{q},dNquad{q}] = shapefunc2DLobatto(xq(:,1),xq(:,2),xiBEM);
end
% Singular elements: 12x12 quadrature in each Lobatto subelement.
[xq,wq,~] = gaussQuad2d(12,12);
xgpSub = []; wgpSub = [];
for j = 1:length(xiBEM)-1
    for i = 1:length(xiBEM)-1
        dx = (xiBEM(i+1)-xiBEM(i))/2;
        dy = (xiBEM(j+1)-xiBEM(j))/2;
        xc = (xiBEM(i+1)+xiBEM(i))/2;
        yc = (xiBEM(j+1)+xiBEM(j))/2;
        xgpSub = [xgpSub; xc+dx*xq(:,1), yc+dy*xq(:,2)];
        wgpSub = [wgpSub; dx*dy*wq];
    end
end
[Nsub,dNsub] = shapefunc2DLobatto(xgpSub(:,1),xgpSub(:,2),xiBEM);
Nquad{6} = Nsub; dNquad{6} = dNsub; wquad{6} = wgpSub;
X = m.nodesBEM;
n = size(X,1);
L = zeros(n);
C = zeros(n,1);
rhs = zeros(size(b));
for el = 1:m.nelBEM
    conn = m.connBEM(el,:);
    xyz = X(conn,:);
    sizeEl = norm(max(xyz)-min(xyz));
    ratio = vecnorm(X-Ncenter*xyz,2,2)/sizeEl;
    rule = 1+sum(ratio < distRatio,2);
    rule(conn) = 6;
    % Nonmatching rigid edges can contain additional collocation points.
    candidates = find(rule~=6 & all(X>=min(xyz)-1e-8 & X<=max(xyz)+1e-8,2));
    for j = candidates'
        uv = [0;0];
        for it = 1:10
            [T,dT] = shapefunc2DLobatto(uv(1),uv(2),xiBEM);
            step = (dT(:,:,1)*xyz)'\(X(j,:)-T*xyz)';
            uv = uv+step;
            if norm(step)<1e-10, break; end
        end
        if all(abs(uv)<=1+1e-8) && norm(X(j,:)-T*xyz)<1e-8
            rule(j) = 6;
        end
    end
    for q = 1:6
        rows = find(rule==q);
        if isempty(rows), continue; end
        S = Nquad{q};
        pos = S*xyz;
        J = areaVectors(dNquad{q},xyz);
        weight = wquad{q}'/(4*pi);
        dx = pos(:,1)'-X(rows,1);
        dy = pos(:,2)'-X(rows,2);
        dz = pos(:,3)'-X(rows,3);
        dzp = pos(:,3)'-(4-X(rows,3)); % reflection across z = 2
        xy2 = dx.^2+dy.^2;
        r = sqrt(xy2+dz.^2);
        rp = sqrt(xy2+dzp.^2);
        xyJ = dx.*J(:,1)'+dy.*J(:,2)';
        direct = (xyJ+dz.*J(:,3)').*weight./r.^3;
        image = (xyJ+dzp.*J(:,3)').*weight./rp.^3;
        L(rows,conn) = L(rows,conn)+(direct-image)*S;
        C(rows) = C(rows)-sum(direct+image,2);
        if any(m.semNodeBEM(conn))
            G = ((1./r-1./rp).*(weight.*vecnorm(J,2,2)'))*S;
            rhs(rows,:) = rhs(rows,:)+G*b(conn,:);
        end
    end
end
L(1:n+1:end) = L(1:n+1:end)+C';
end
