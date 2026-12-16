function results = validatePlateLobatto(cases)
% Run from the repository root with addpath validation; validatePlateLobatto
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'composite'),fullfile(root,'sem_core'));
if nargin == 0
    cases = {'skew0','skew30','skew45','trap02','trap04','trap06'};
end
results = struct;
for k = 1:numel(cases)
    name = cases{k};
    solve = str2func(['main_' name 'CompPlateFSILobatto']);
    family = regexprep(name,'([0-9]+)$','Comp_$1_');
    prefix = fullfile(root,'composite','geometry',family);
    meshes = {[prefix '5x5_']};
    if isfile([prefix '10x10_1'])
        meshes(2:3) = {[prefix '10x10_'],[prefix '15x15_']};
    else
        folder = tempname;
        mkdir(folder);
        cleanup = onCleanup(@() rmdir(folder,'s'));
        meshes{2} = fullfile(folder,[family '6x6_']);
        refinePair(meshes{1},meshes{2});
    end
    for j = 1:numel(meshes)
        m = solve(meshes{j},false);
        assert(isequal(sort(nonzeros(m.semNodeBEM)),(1:m.non)'));
        assert(m.non == (sqrt(m.nel)*(m.N-1)+1)^2);
        assert(max([m.dryResidual m.fluidResidual m.wetResidual]) < 1e-8);
        wet = m.wfreq2(1:8);
        assert(isreal(wet) && all(isfinite(wet) & wet>0 & wet<m.freqHz(1:8)));
        results.(name)(j,:) = [m.nel m.freqHz(1) wet'];
        if j>1
            change = max(abs(wet./previous-1));
            fprintf('Maximum change in first eight wet frequencies %.4f%%\n',100*change);
            assert(change < 0.02,'Check mesh sensitivity for %s',name);
        end
        previous = wet;
    end
    clear cleanup
end
end

function refinePair(src,dst)
% Insert u=v=0.5 on the two unit-weight NURBS patches only.
before = openedFiles();
p = iga2Dmesh(src,2,1);
for fid = reshape(setdiff(openedFiles(),before),1,[]), fclose(fid); end
for k = 1:2
    assert(all(p.nodes{k}(:,4)==1));
    p = hrefine2D(p,k,1,1);
    fid = fopen([dst num2str(k)],'w');
    for knots = {p.knots.V{k},p.knots.U{k}}
        fprintf(fid,'%d\n',numel(knots{1}));
        fprintf(fid,'%.16g ',knots{1});
        fprintf(fid,'\n');
    end
    fprintf(fid,'%d\n',prod(p.number{k}));
    fprintf(fid,'%.16g %.16g %.16g %.16g\n',reshape(p.cPoints{k},4,[]));
    fclose(fid);
end
for k = 3:10
    copyfile([src num2str(k)],[dst num2str(k)]);
end
end
