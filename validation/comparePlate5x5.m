function T = comparePlate5x5(names)
% Execute original numerical statements in temporary functions without plots.
root = fileparts(fileparts(mfilename('fullpath')));
base = fullfile(root,'composite');
addpath(base,fullfile(root,'sem_core'),fullfile(base,'geometry'));
if nargin==0
    names = {'skew0','skew30','skew45','trap02','trap04','trap06'};
end
folder = tempname;
mkdir(folder);
addpath(folder);
cleanup = onCleanup(@() removeCopies(folder));
T = table();
for k=1:numel(names)
    name = names{k};
    main = ['main_' name 'CompPlateFSI'];
    prefix = [regexprep(name,'([0-9]+)$','Comp_$1') '_5x5_'];
    code = fileread(fullfile(base,[main '.m']));
    code = code(strfind(code,'tStart = cputime;'):strfind(code,'wetV = wV(:,ind);')-1);
    code = regexprep(code,'(?m)^(addpath|figure;|iga2DmeshPlotNURBS|axis off|plotModeShapes|        disp\(''b empty'')[^\n]*','');
    code = regexprep(code,'FileName = ''[^'']+'';',['FileName = ''' prefix ''';']);
    fun = ['original_' name];
    fid = fopen(fullfile(folder,[fun '.m']),'w');
    fprintf(fid,'function [freqHz,wfreq2,stSeq] = %s()\n%s\nend\n',fun,code);
    fclose(fid);
    rehash
    fprintf('Original %s\n',prefix);
    before = openedFiles();
    rng(0);
    [d,w,seq] = feval(fun);
    for fid = reshape(setdiff(openedFiles(),before),1,[]), fclose(fid); end
    rng(0);
    m = feval([main 'Lobatto'],prefix,false,5,128);
    assert(isequal(seq,m.stSeq) && m.nel==25);
    d=d(1:8); w=w(1:8); D=m.freqHz(1:8); W=m.wfreq2(1:8);
    assert(isreal([d w D W]) && all(isfinite([d w D W]),'all'));
    rows = table(repmat(string(name),8,1),(1:8)',d,D,100*(D-d)./d,w,W,100*(W-w)./w, ...
        'VariableNames',{'Case','Mode','DryOriginalHz','DryIntegratedHz','DryChangePct','WetOriginalHz','WetIntegratedHz','WetChangePct'});
    T = [T;rows];
    disp(rows);
end
end

function removeCopies(folder)
rmpath(folder);
rmdir(folder,'s');
end
