%==========================================================================
% Project       : TÜBİTAK 3501 (125M858)
% Method        : Chebyshev Spectral Element Method (SEM)
% Meshing       : NURBS-Based Coarse-Quad Meshing
%
% Description   :
%  This code performs hydroelastic vibration analysis of vertical 
%  rectangular composite plates lie on x-y plane and partially in 
%  contact with fluid from one side using coupled SEM-BEM framework 
%  along with a NURBS-based coarse-quad meshing tecnique.
%
% Authors       : M. Erden Yildizdag, Bekir Bediz
%==========================================================================
clc; clear; close all;
%
tStart = cputime;
%-Add Path:
addpath('../sem_core/')
addpath('geometry')
%-Read the Geometry:
FileName = 'vertRectComp_04_5x2_Wall_';
semPatch = [1]; %Enter # SEM Patches
bemPatch = [2:6]; %Enter # BEM Patches
numPatch = 6;
%-Thickness:
t = 0.01;
%-Stacking Sequence:
stSeq = [90 0 0 90];
%-Material ID:
materialID = 'rectComposite';
%-Order of SEM elements:
N = 5;
%-Number of Modes to be extracted:
modeNum = 128;
%-Number of Modes to be plotted:
modeNumPlot = 8;
%-Element Type
ET = 3; % 1: Plate on x-y plane (3 DOF)
        % 2: Shell in 3D (6 DOF)
        % 3: Composite Plate on x-y plane (5 DOF)
        % 4: Composite Shell in 3D (6 DOF)
%-DOF per Sampling Point:
shell_dof = 5;
fluid_dof = 1;
%-Formulation
form = 1;
%----------------
% Pre-Processing
%----------------
tic;
%
Nurbs2D = iga2Dmesh(FileName,numPatch,1);
toc;
%
tic;
sembem2D = sembem2DmeshLobatto(Nurbs2D,N,semPatch,bemPatch,shell_dof,fluid_dof);
sembem2D.t = t;
sembem2D.stSeq = stSeq;
sembem2D.ET = ET;
%sembem2D.shell_dof = shell_dof;
sembem2D.form = form;
sembem2D.N = N;
sembem2D.non = size(sembem2D.nodes,1);
sembem2D.dof = sembem2D.non*shell_dof;
sembem2D.matProp = get_material_property(materialID);
%
toc;
tic;
%----------
% Solution
%----------
[K,M] = global2D(sembem2D);
toc;
%-Boundary Conditions:
tic;
x_max = max(sembem2D.nodes(:,1));
x_min = min(sembem2D.nodes(:,1));
y_max = max(sembem2D.nodes(:,2));
y_min = min(sembem2D.nodes(:,2));
%
ind1 = find(sembem2D.nodes(:,1)<x_min+1E-5|sembem2D.nodes(:,1)>x_max-1E-5);
ind2 = find(sembem2D.nodes(:,2)<y_min+1E-5|sembem2D.nodes(:,2)>y_max-1E-5);
BounNodes = unique([5.*ind1-4; 5.*ind1-3; 5.*ind1-2; 5.*ind1; 5.*ind2-4; 5.*ind2-3; 5.*ind2-2; 5.*ind2-1]);
K(BounNodes,:) = []; K(:,BounNodes) = [];
M(BounNodes,:) = []; M(:,BounNodes) = [];
toc;
tic;
%-Eigenvalue Solver
sigma = 0.0;
%[V,freq] = eigs(K,M,modeNum,sigma);
[V,freq] = eigs(K,M,modeNum,'sm');
%[freq,loc] = sort((sqrt(diag(freq)-sigma)));
[freq,loc] = sort((sqrt(diag(freq))));
toc;
V = V(:,loc);
freqHz = freq/2/pi;
%
U = zeros(size(V,1), size(V,2));
for i=1:size(V,2)
    U(:,i) = V(:,i);
end
% Mass normalization of mode shapes
UN = zeros(size(U,1),size(U,2));
Mnorm = diag(U'*(M)*U).^(1/2);
for i=1:size(U,2)
    UN(:,i)=U(:,i)/Mnorm(i);
end
%
all_nodes = 1:sembem2D.dof;
active = setdiff(all_nodes,BounNodes);
uModes = zeros(sembem2D.dof,modeNum);
uModes(active,1:modeNum) = uModes(active,1:modeNum) + UN(:,1:modeNum);
sembem2D.uModes = uModes;
sembem2D.freq = freq;
sembem2D.freqHz = freqHz;
% % %-----------------
% % % Post-Processing
% % %-----------------
% plotModeShapes(sembem2D,modeNumPlot);
%---------------------------------------------
% Displacement Amplitudes at BEM nodes (in Z)
%---------------------------------------------
tic;
countBEM = size(sembem2D.nodesBEM,1);
b = zeros(countBEM,modeNum);
ind = find(sembem2D.semNodeBEM > 0);
b(ind,:) = uModes(5*sembem2D.semNodeBEM(ind)-2,:);
%
H = zeros(countBEM,countBEM);
G = zeros(countBEM,countBEM);
C = zeros(countBEM,countBEM);
%------------------------------------
% Gaussian Quadrature
[xgp,wgp,ngp] = gaussQuad2d(4,4);
xiBEM = lobat(N);
[N, dN] = shapefunc2DLobatto(xgp(:,1),xgp(:,2),xiBEM);
[Ncenter,~] = shapefunc2DLobatto(0,0,xiBEM);
% Distance-based quadrature (dist/element diagonal).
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
%------------------------------------
for j = 1:countBEM
    node_i = sembem2D.nodesBEM(j,:);
    node_ip = [node_i(1), -node_i(2), node_i(3)];
    for m = 1:size(sembem2D.connBEM,1)
        conn = sembem2D.connBEM(m,:);
        xyz = sembem2D.nodesBEM(conn,:);
        dist = norm(node_i-Ncenter*xyz);
        onElement = any(conn == j);
        % Wall edges may contain collocation points absent from conn.
        if ~onElement && all(node_i >= min(xyz)-1E-8) && all(node_i <= max(xyz)+1E-8)
            uv = [0;0];
            for it = 1:10
                [Nt,dNt] = shapefunc2DLobatto(uv(1),uv(2),xiBEM);
                duv = (dNt(:,:,1)*xyz)'\(node_i-Nt*xyz)';
                uv = uv+duv;
                if norm(duv) < 1E-10
                    break
                end
            end
            [Nt,~] = shapefunc2DLobatto(uv(1),uv(2),xiBEM);
            onElement = all(abs(uv) <= 1+1E-8) && norm(node_i-Nt*xyz) < 1E-8;
        end
        if onElement
            Ng = Nsub; dNg = dNsub; wg = wgpSub;
        else
            elSize = norm(max(xyz)-min(xyz));
            q = 1+sum(dist/elSize < distRatio);
            Ng = Nquad{q}; dNg = dNquad{q}; wg = wquad{q};
        end
        for g = 1:length(wg)
            posj = Ng(g,:)*xyz;
            a1j = dNg(1,:,g)*xyz;
            a2j = dNg(2,:,g)*xyz;
            J = norm(cross(a1j,a2j));
            nj = cross(a1j,a2j)/J;
            r_vector = posj-node_i;
            r_vectorp = posj-node_ip;
            r = norm(r_vector);
            rp = norm(r_vectorp);
            dr_dn = dot(r_vector,nj)/r;
            drp_dn = dot(r_vectorp,nj)/rp;
            G(j,conn) = G(j,conn) + ((1/(4*pi*r)-1/(4*pi*rp))*wg(g)*J).*Ng(g,:);
            H(j,conn) = H(j,conn) + ((-dr_dn/(4*pi*r^2)+drp_dn/(4*pi*rp^2))*wg(g)*J).*Ng(g,:);
            C(j,j) = C(j,j) + (-dr_dn/(4*pi*r^2)-drp_dn/(4*pi*rp^2))*wg(g)*J;
        end
    end
end
%
phi = (C-H)\(G*b);
a = zeros(modeNum,modeNum);
for i = 1:modeNum
    for el = 1:size(sembem2D.connBEM,1)
        %
        phi_el = phi(sembem2D.connBEM(el,:),i);
        eigvec_el = b(sembem2D.connBEM(el,:),:);
        xn = sembem2D.nodesBEM(sembem2D.connBEM(el,:),1);
        yn = sembem2D.nodesBEM(sembem2D.connBEM(el,:),2);
        zn = sembem2D.nodesBEM(sembem2D.connBEM(el,:),3);
        for g=1:ngp
            %
            posj = [N(g,:)*xn; N(g,:)*yn; N(g,:)*zn];
            a1j = [dN(1,:,g)*xn; dN(1,:,g)*yn; dN(1,:,g)*zn];
            a2j = [dN(2,:,g)*xn; dN(2,:,g)*yn; dN(2,:,g)*zn];
            J = norm(cross(a1j,a2j));
            phi_g = N(g,:)*phi_el;
            eigvec_g = N(g,:)*eigvec_el;
            for j = 1:modeNum
                a(i,j) = a(i,j) + (1000*wgp(g)*J).*(phi_g*(eigvec_g(j)));
            end
        end
    end
end
A = eye(modeNum,modeNum);
c = zeros(modeNum,modeNum);
for i = 1:modeNum
    c(i,i) = sembem2D.freq(i)^2;
end
[wV, wfreq] = eig(c,(a+A));
wfreq = diag(wfreq);
[wfreq2,ind] = sort((sqrt(real(wfreq))./(2*pi)));
wetV = wV(:,ind);
toc;
tEnd = cputime-tStart;
% ------------------------------------------------------------------------
% ----- PLOT WET MODES ---------------------------------------------------
% ------------------------------------------------------------------------
% % numWmode = 8;
% % for k = 1:numWmode
% %     wetModeDisp = 0.*sembem2D.uModes(:,k);
% %     for j = 1:modeNum
% %         wetModeDisp = wetModeDisp - (wetV(j,k)).*sembem2D.uModes(:,j);
% %     end
% %     if max(wetModeDisp(3:5:end)) > -min(wetModeDisp(3:5:end))
% %         modesign = 1;
% %         clim1 = max(wetModeDisp(3:5:end));
% %     else
% %         modesign = -1;
% %         clim1 = -min(wetModeDisp(3:5:end));
% %     end
% %     % clim1 = max(abs(min(wetModeDisp(indW))),abs(max(wetModeDisp(indW))));
% %     figure;
% %     hold on
% %     for el = 1:sembem2D.nel
% %         %
% %         nconn = sembem2D.conn(el,5:5:end)./5;
% %         %
% %         x_el = reshape(sembem2D.nodes(nconn,1),sembem2D.N,sembem2D.N);
% %         y_el = reshape(sembem2D.nodes(nconn,2),sembem2D.N,sembem2D.N);
% %         u_el = reshape(wetModeDisp(sembem2D.conn(el,3:5:end)),sembem2D.N,sembem2D.N);
% %         %
% %         surf(x_el,y_el,modesign.*u_el)
% %         %
% %     end
% %     hold off
% %     axis equal
% %     axis off
% %     box on
% %     shading interp
% %     colormap jet
% %     caxis([-clim1 clim1])
% %     view(0,90)
% % end