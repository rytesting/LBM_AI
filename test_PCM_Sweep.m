function test_PCM_Sweep(showWindow)
% Run a small regression against uninterrupted single-case solves.
% test_PCM_Sweep(true) also checks the live figure in MATLAB.
if nargin < 1, showWindow = false; end
root = pwd;
oldPath = path;
addpath(fileparts(mfilename('fullpath')));
work = tempname;
mkdir(work);
cleanup = onCleanup(@() restore(root,oldPath,work));
cd(work);

p = struct('lx',12,'nReports',6,'FoEnd',0.025,'Ra',1000,'Pr',1, ...
    'Ste',0.5,'verbose',false,'showPlots',false);
names = {'Ra','Ste','Pr','Fo'};
sets = {[0 1000 5000],[0.25 1],[0.5 2],[0.001 0.025]};
for k = 1:numel(names)
    settings = p;
    settings.useParallel = false;
    settings.saveResults = k == 1;
    settings.showPlots = showWindow && k == 1;
    if k == 2, settings.Tcold = -0.1; end
    [runs,folder] = PCM_Sweep(names{k},sets{k},settings);
    if k == 1
        saved = load(fullfile(folder,'case_02_Ra_1000.mat'));
        assert(isequaln(runs{2},saved.r),'Saved result changed.');
    else
        assert(isempty(folder),'Saving should be off.');
    end
    if settings.showPlots
        figs = findall(0,'Type','figure','Name','PCM melting | Parameter comparison');
        assert(numel(figs)==1 && numel(findall(figs,'Type','image'))==2*numel(runs));
        close(figs);
    end
    key = names{k};
    if strcmp(key,'Fo'), key = 'FoEnd'; end
    for j = 1:numel(sets{k})
        referenceOptions = p;
        if k == 2, referenceOptions.Tcold = -0.1; end
        referenceOptions.(key) = sets{k}(j);
        expected = PCM_Melting_D2Q9_TRT(referenceOptions);
        assert(isequaln(orderfields(rmfield(expected,'runtime')), ...
            orderfields(rmfield(runs{j},'runtime'))),'Sweep and single case differ.');
    end
end
fprintf('All nine sweep results match the standalone solver.\n');
end

function restore(root,oldPath,work)
cd(root);
path(oldPath);
rmdir(work,'s');
end
