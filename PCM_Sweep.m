function [results, folder] = PCM_Sweep(number, values, options)
% PCM_SWEEP  Run the PCM solver side by side, varying one parameter.
%   PCM_Sweep                         % use the settings below
%   r = PCM_Sweep('Ste',[0.25 0.5 1]);
%   r = PCM_Sweep('Pr',[0.5 1 2],struct('lx',48,'FoEnd',0.2));
%   plot(r{2}.history.Fo,r{2}.history.meanFl)
%
% Press Run after editing these settings, or pass arguments as above.
if nargin < 1, number = 'Ra'; end    % Change to 'Ste', 'Pr' or 'Fo'.
switch lower(char(number))
    case 'ra',           key = 'Ra';    suggested = [0 1e4 5e4];
    case 'ste',          key = 'Ste';   suggested = [0.25 0.5 1];
    case 'pr',           key = 'Pr';    suggested = [0.5 1 2];
    case {'fo','foend'}, key = 'FoEnd'; suggested = [0.05 0.10 0.20];
    otherwise
        error('PCM_Sweep:Input','Choose Ra, Ste, Pr or Fo. Nu is a measured output.');
end
if nargin < 2, values = suggested; end
if nargin < 3, options = struct(); end
% Change shared settings here. Other inputs inherit the original defaults.
defaults = struct('lx',48,'FoEnd',0.20,'nReports',40, ...
                  'showPlots',true,'useParallel',true,'saveResults',true);

assert(isstruct(options) && isscalar(options),'Use one options structure.');
keys = fieldnames(defaults);
for j = 1:numel(keys)
    if ~isfield(options,keys{j}), options.(keys{j}) = defaults.(keys{j}); end
end
assert(isnumeric(values) && isreal(values) && isvector(values) && ...
    numel(values)>=2 && all(isfinite(values)) && numel(unique(values))==numel(values), ...
    'Supply at least two distinct finite values.');
assert(all(values>0) || (strcmp(key,'Ra') && all(values>=0)), ...
    'Use positive values. Only Ra can be zero.');
n = numel(values);
show = options.showPlots;
useParallel = options.useParallel;
writeFiles = options.saveResults;
options = rmfield(options,{'useParallel','saveResults'});
options.showPlots = false;
options.verbose = false;
folder = '';
cases = cell(1,n);
labels = cell(1,n);
for j = 1:n
    cases{j} = options;
    cases{j}.(key) = values(j);
    labels{j} = sprintf('%s = %.8g',key,values(j));
end

% The client keeps all maps. Only current distributions and history need
% to travel back to a worker. No figure handles or files on the workers.
results = cell(1,n);
state = cell(1,n);
active = 1:n;
workers = 0;
report = 0;
while ~isempty(active)
    report = report+1;
    inputs = cases(active);
    previous = state(active);
    batch = cell(size(active));
    parfor (b = 1:numel(active), workers)
        batch{b} = PCM_Melting_D2Q9_TRT(inputs{b},previous{b});
    end
    done = false(size(active));
    for b = 1:numel(active)
        j = active(b);
        r = batch{b};
        count = numel(r.history.Fo);
        if report == 1
            maps = zeros(r.parameters.lx,r.parameters.lx,count);
            results{j} = struct('flSnapshots',maps,'TSnapshots',maps, ...
                'USnapshots',maps,'VSnapshots',maps,'HSnapshots',maps);
        end
        results{j}.flSnapshots(:,:,report) = r.fl;
        results{j}.TSnapshots(:,:,report) = r.T;
        results{j}.USnapshots(:,:,report) = r.U;
        results{j}.VSnapshots(:,:,report) = r.V;
        results{j}.HSnapshots(:,:,report) = r.H;
        done(b) = report == count;
        if done(b)
            fields = fieldnames(r);
            for m = 1:numel(fields)
                results{j}.(fields{m}) = r.(fields{m});
            end
            state{j} = [];
        else
            state{j} = struct('fIn',r.fIn,'gIn',r.gIn,'history',r.history,'runtime',r.runtime);
        end
    end
    if report == 1 && show
        ui = makeWindow(labels,batch);
    end
    if show && isgraphics(ui.fig)
        for b = 1:numel(active)
            updatePanel(ui,active(b),batch{b},report);
        end
        drawnow;
    end
    active = active(~done);
    if report == 1
        % Initialise and validate every case locally before starting a pool.
        workers = workerCount(useParallel,n);
    end
end

if writeFiles
    root = fullfile(pwd,'PCM_results');
    if ~exist(root,'dir'), mkdir(root); end
    folder = tempname(root);
    [ok,msg] = mkdir(folder);
    if ~ok, error('%s',msg); end
    fprintf('Results folder %s\n',folder);
end
for j = 1:n
    r = results{j};
    fprintf('%s   Fo %.5g   melted %.2f%%   last interval NuHot %.4g\n', ...
        labels{j},r.history.Fo(end),100*r.history.meanFl(end),r.history.NuHot(end));
    if writeFiles
        save(fullfile(folder,sprintf('case_%02d_%s_%g.mat',j,key,values(j))),'r');
    end
end
end

function count = workerCount(requested,n)
count = 0;
if requested && exist('gcp','file') && license('test','Distrib_Computing_Toolbox')
    try
        pool = gcp('nocreate');
        if isempty(pool)
            cluster = parcluster('local');
            pool = parpool(cluster,min(n,cluster.NumWorkers));
        end
        count = min(n,pool.NumWorkers);
    catch err
        warning('PCM_Sweep:Pool','Using local stepping. Pool unavailable: %s',err.message);
    end
end
if count > 1
    fprintf('Running %d cases on %d parallel workers.\n',n,count);
else
    fprintf('Running %d cases on one MATLAB session, one report at a time.\n',n);
end
end

function ui = makeWindow(labels,batch)
n = numel(labels);
cols = min(n,4);
rows = ceil(n/cols);
ui.fig = figure('Name','PCM melting | Parameter comparison','NumberTitle','off', ...
    'Color','w','Units','normalized','Position',[0.05 0.08 0.9 0.82]);
layout = tiledlayout(ui.fig,2*rows+1,2*cols,'TileSpacing','compact','Padding','compact');
p = batch{1}.parameters;
colors = lines(n);
ui.temp = gobjects(1,n);
ui.liquid = gobjects(1,n);
ui.info = gobjects(1,n);
ui.curve = gobjects(n,2);
maxFo = max(cellfun(@(r) r.parameters.FoEnd,batch));
for j = 1:n
    first = 4*cols*floor((j-1)/cols)+2*mod(j-1,cols)+1;
    for field = 1:2
        ax = nexttile(layout,first+(field-1)*2*cols,[1 2]);
        image = imagesc(ax,batch{j}.x,batch{j}.y,batch{j}.fl.');
        axis(ax,'image');
        set(ax,'YDir','normal','XTick',[0 0.5 1],'YTick',[0 0.5 1]);
        if field == 1
            ui.temp(j) = image;
            caxis(ax,[p.Tcold p.Thot]);
            colormap(ax,parula(128));
            title(ax,labels{j},'Color',colors(j,:));
            ylabel(ax,'Temperature');
        else
            ui.liquid(j) = image;
            caxis(ax,[0 1]);
            colormap(ax,winter(128));
            ui.info(j) = title(ax,'Liquid fraction');
            ylabel(ax,'Liquid fraction');
        end
        colorbar(ax);
    end
end
for k = 1:2
    ax = nexttile(layout,4*rows*cols+1+(k-1)*cols,[1 cols]);
    hold(ax,'on'); grid(ax,'on'); xlim(ax,[0 maxFo]); xlabel(ax,'Fourier number, Fo');
    for j = 1:n
        ui.curve(j,k) = plot(ax,NaN,NaN,'LineWidth',1.6, ...
            'Color',colors(j,:),'DisplayName',labels{j});
    end
    if k == 1
        ylabel(ax,'Melted (%)'); ylim(ax,[0 100]);
        legend(ax,labels,'Location','northwest','Interpreter','none');
    else
        ylabel(ax,'Hot-wall Nu (interval mean)');
    end
end
end

function updatePanel(ui,j,r,k)
h = r.history;
set(ui.temp(j),'CData',r.T.');
set(ui.liquid(j),'CData',r.fl.');
set(ui.info(j),'String',sprintf('Fo %.5g  |  %.1f%% melted',h.Fo(k),100*h.meanFl(k)));
set(ui.curve(j,1),'XData',h.Fo(1:k),'YData',100*h.meanFl(1:k));
if k > 1
    mid = 0.5*(h.Fo(1:k-1)+h.Fo(2:k));
    set(ui.curve(j,2),'XData',mid,'YData',h.NuHot(2:k));
end
end
