function result = main_trap04CompPlateFSILobatto(FileName,showPlots,N,modeNum)
% Integrated plate and tank. Pass a NURBS file prefix including the final underscore.
if nargin < 1 || isempty(FileName), FileName = 'trapComp_04_15x15_'; end
if nargin < 2, showPlots = nargout == 0; end
if nargin < 3, N = 5; end
if nargin < 4, modeNum = 128; end
stSeq = [90 0 90 0 90];
result = integratedPlateFSI(FileName,showPlots,N,modeNum,stSeq);
end
