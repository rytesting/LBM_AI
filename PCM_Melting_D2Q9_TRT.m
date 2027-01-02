function result = PCM_Melting_D2Q9_TRT(options, checkpoint)
% PCM_MELTING_D2Q9_TRT  Natural convection and melting in a square cavity.
% Save this file on the MATLAB path. No toolboxes or input files are needed.
%   r = PCM_Melting_D2Q9_TRT();                         % live demonstration
%   s = PCM_Melting_D2Q9_TRT(struct('Ra',0));           % Stefan check
%   p = struct('lx',64,'showPlots',false,'FoEnd',0.20);
%   r = PCM_Melting_D2Q9_TRT(p);                        % batch example
%   plot(r.history.Fo,r.history.meanFl)
%   imagesc(r.x,r.y,r.fl.'); axis xy equal tight; colorbar
%   PCM_Sweep('Ra',[0 1e4 5e4]);                        % live comparison
% PCM_Sweep supplies a second argument to compute one report at a time.
% It handles the plots, snapshot collection and saving on the client.
%
% All cells start as stationary solid at Tcold. At Fo = 0 the left wall
% steps to Thot. The right wall stays at Tcold. Top and bottom are insulated.
% Gravity points down. Warm melt rises at the left wall and flows right
% along the top. All four exterior walls are stationary and no-slip.
%
% fIn(i,x,y) carries pressure and momentum. gIn(i,x,y) carries enthalpy.
% In the loop, moment fields are [1,lx,ly]. Returned maps are [lx,ly].
% x and y increase rightward and upward. Transpose maps for MATLAB plots.
% history.NuHot and NuCold are interval averages, positive to the right.
% At step 0 no interval exists, so Nu is NaN. Stefan errors apply only
% to the one-phase conduction test before the front reaches x/L = 1.
% history.deltaH, Qhot and Qcold are in lattice units per unit depth.
% Increase nReports for a smoother animation. This also stores more maps.
% The direction order follows the supplied Latt cylinder, Zulkefli/Yeoh
% bubble and natural-convection examples. See references at end of file.

%% DOMAIN SETUP AND INPUTS
simulationTimer = tic;
oneReport = nargin == 2;
% Edit the defaults here, or override individual fields in options.
p.lx = 80;                 % cell centres per side, walls half a link away
p.Ra = 5e4;                % zero disables buoyancy
p.Pr = 1;                  % kinematic viscosity / thermal diffusivity
p.Ste = 0.5;               % cp*(Thot-Tm)/Lh
p.Thot = 1;
p.Tm = 0;                  % pure PCM, sharp melting temperature
p.Tcold = 0;               % try -0.1 for initially subcooled solid
p.FoEnd = 0.50;            % stop at alpha*time/L^2, not steady state
p.UffLimit = 0.12;         % lattice free-fall speed bound for time scaling
p.nReports = 40;           % history samples after the initial state
p.showPlots = true;
p.verbose = true;
if nargin < 1, options = struct(); end
p = checkInputs(p,options);
if oneReport
    p.showPlots = false;
    p.verbose = false;
end
lx = p.lx; ly = lx; L = lx;
x = ((1:lx)-0.5)/L;
y = ((1:ly)-0.5)/L;
rho_0 = 1; cp = 1;         % common density and heat capacity in both phases
dT = p.Thot-p.Tm;          % superheat scale for Ra, Ste and both wall Nu
Lh = cp*dT/p.Ste;
% Tref = Tm makes Hs = 0, Hl = Lh. For 0 < H < Lh the cell stays at Tm.
% Equal, constant k and cp give one alpha everywhere, including the solid.

% D2Q9 directions            0   E   N   W   S    NE    NW    SW    SE
t   = [4/9 1/9 1/9 1/9 1/9  1/36  1/36  1/36  1/36];
cx  = [  0   1   0  -1   0     1    -1    -1     1];
cy  = [  0   0   1   0  -1     1     1    -1    -1];
opp = [  1   4   5   2   3     8     9     6     7];
cs2 = 1/3;

%% LATTICE SCALING AND TRT RELAXATION
% dx = dt = 1. In physical units dx = Lphys/lx and
% dt = alpha*dx^2/alphaPhys. Multiply lattice speeds by dx/dt.
% Ra = gBeta*dT*L^3/(nu*alpha). Choose an integer final step so that
% every grid reaches exactly the requested Fourier number.
alphaMax = min([0.08,0.10/p.Pr,p.UffLimit*L/sqrt(max(p.Ra,1)*p.Pr)]);
maxT = ceil(p.FoEnd*L^2/alphaMax);
alpha = p.FoEnd*L^2/maxT;
nu = p.Pr*alpha;
gBeta = p.Ra*nu*alpha/(dT*L^3);
tauFp = 0.5 + nu/cs2;             % even f mode fixes viscosity
tauFm = 0.5 + (3/16)/(tauFp-0.5); % odd f mode for halfway bounce-back
wFp = 1/tauFp; wFm = 1/tauFm;
tauGm = 0.5 + alpha/cs2;          % odd g mode fixes thermal diffusivity
wGm = 1/tauGm; wGp = 2-wGm;       % optimal TRT condition for the interface
if (~oneReport || isempty(checkpoint)) && min(tauFp,tauGm) < 0.525
    warning('A transport relaxation time is near 0.5. Check resolution and stability.');
end
if p.verbose
    fprintf('%dx%d   Ra=%g   Pr=%g   Ste=%g   %d steps to Fo=%g\n', ...
        lx,ly,p.Ra,p.Pr,p.Ste,maxT,p.FoEnd);
    fprintf('nu=%.6g   alpha=%.6g   tau_f(+,-)=(%.5f,%.5f)   tau_g(+,-)=(%.5f,%.5f)\n', ...
        nu,alpha,tauFp,tauFm,1/wGp,tauGm);
    fprintf('   step       Fo    mean_fl   Nu_hot   Nu_cold   Ma_max    energy err\n');
end

%% INITIALISATION
H0 = cp*(p.Tcold-p.Tm);            % fully solid, even if Tcold = Tm
fIn = zeros(9,lx,ly); gIn = fIn;
for i = 1:9
    fIn(i,:,:) = t(i)*rho_0;
    gIn(i,:,:) = t(i)*H0;
end
% Use the discrete initial enthalpy for the energy audit. This avoids
% dividing a round-off difference by zero before any wall heat enters.
initialH = sum(gIn,1);
fOut = fIn; gOut = gIn;
% Cache pull-streaming indices. The wall maps replace periodic links.
[streamF,streamG] = streamIndices(lx,ly,cx,cy,opp);
east = [2 6 9]; west = opp(east);
hotBC = reshape(2*t(east)*cp*(p.Thot-p.Tm),3,1,1);
coldBC = reshape(2*t(west)*cp*(p.Tcold-p.Tm),3,1,1);
Qhot = 0; Qcold = 0;               % cumulative input at left and loss at right
QhotOld = 0; QcoldOld = 0;
samples = round(linspace(0,maxT,min(maxT,p.nReports)+1));
n = numel(samples);
history = struct();
names = {'Fo','meanFl','NuHot','NuCold','MaMax','solidSpeed','massErr', ...
         'energyErr','Qhot','Qcold','deltaH','stefanFront','frontError','tempRMSE'};
for j = 1:numel(names), history.(names{j}) = nan(1,n); end
history.step = samples;
firstCycle = 0;
lastCycle = maxT;
elapsed = 0;
k = 1;
if oneReport
    if ~isempty(checkpoint)
        % Resume before collision at the previous report. Recompute the
        % moments there, but do not count its heat flux a second time.
        history = checkpoint.history;
        fIn = checkpoint.fIn;
        gIn = checkpoint.gIn;
        elapsed = checkpoint.runtime;
        k = find(isnan(history.Fo),1);
        firstCycle = samples(k-1);
        Qhot = history.Qhot(k-1); QhotOld = Qhot;
        Qcold = history.Qcold(k-1); QcoldOld = Qcold;
    end
    lastCycle = samples(k);
else
    front = zeros(lx,ly,n);        % liquid fraction snapshots for contours
    Tsnap = zeros(lx,ly,n);
    Usnap = zeros(lx,ly,n);
    Vsnap = zeros(lx,ly,n);
    Hsnap = zeros(lx,ly,n);
end
isStefan = p.Ra == 0 && p.Tcold == p.Tm;
if isStefan
    lambda = fzero(@(z) sqrt(pi)*z.*exp(z.^2).*erf(z)-p.Ste,[0,10]);
end
fig = [];
if p.showPlots
    fig = figure('Name','PCM melting | D2Q9 TRT', ...
                 'Position',[70 60 960 760]);
end

%% MAIN LOOP (TIME CYCLES)
% Recover both fields at the same time level before either collision.
for cycle = firstCycle:lastCycle
    % 1. TOTAL ENTHALPY AND INTERFACE (brief, Eqs. 1-3)
    H = sum(gIn,1);
    fl = min(1,max(0,H./Lh));
    sensible = H - Lh.*fl;
    T = p.Tm + sensible./cp;

    % 2. BODY FORCES AND SOLID CONSTRAINT
    % rhoBar represents pressure through p' = cs2*(rhoBar-rho_0).
    % Inertia uses the constant reference density (incompressible equilibrium).
    rhoBar = sum(fIn,1);
    jx = reshape(cx*reshape(fIn,9,[]),1,lx,ly);
    jy = reshape(cy*reshape(fIn,9,[]),1,lx,ly);
    [Fx,Fy] = bodyForce(T,fl,p.Tm,gBeta,rho_0);
    % Trial liquid velocity includes Guo's half-force. The fraction B of
    % each cell reflects populations, the remainder undergoes forced TRT.
    % The mean of pre/post momentum is (1-B)*(j+F/2) for this blend.
    % Use that mean velocity for heat transport and diagnostics.
    B = (1-fl).*(tauFp-0.5)./(fl + (tauFp-0.5));
    uxF = (jx + 0.5.*Fx)./rho_0;
    uyF = (jy + 0.5.*Fy)./rho_0;
    ux = (1-B).*uxF;
    uy = (1-B).*uyF;
    uF2 = uxF.^2 + uyF.^2;
    u2 = ux.^2 + uy.^2;

    % 3. TRANSIENT OUTPUT AND CONSERVATION
    if cycle == samples(k)
        if any(~isfinite(H(:))) || any(~isfinite(rhoBar(:))) || ...
                any(rhoBar(:)<=0) || any(~isfinite(uF2(:)))
            error('Invalid fields at step %d. Check the grid and time scaling.',cycle);
        end
        Fo = alpha*cycle/L^2;
        history.Fo(k) = Fo;
        history.meanFl(k) = mean(fl(:));
        history.MaMax(k) = sqrt(max(u2(:))/cs2);
        history.solidSpeed(k) = sqrt(max([0; reshape(u2(fl==0),[],1)]));
        history.massErr(k) = mean(rhoBar(:))/rho_0-1;
        history.Qhot(k) = Qhot;
        history.Qcold(k) = Qcold;
        history.deltaH(k) = sum(H(:)-initialH(:));
        history.energyErr(k) = (history.deltaH(k)-Qhot+Qcold) / ...
                                max(abs(Qhot)+abs(Qcold),eps);
        if k > 1
            % Link heat over the preceding sample interval, divided by
            % k_cond*dT*ly/L with k_cond = rho_0*cp*alpha and rho_0 = 1.
            scale = L/((cycle-samples(k-1))*ly*cp*alpha*dT);
            history.NuHot(k) = (Qhot-QhotOld)*scale;
            history.NuCold(k) = (Qcold-QcoldOld)*scale;
        end
        QhotOld = Qhot; QcoldOld = Qcold;
        if ~oneReport
            front(:,:,k) = reshape(fl,lx,ly);
            Tsnap(:,:,k) = reshape(T,lx,ly);
            Usnap(:,:,k) = reshape(ux,lx,ly);
            Vsnap(:,:,k) = reshape(uy,lx,ly);
            Hsnap(:,:,k) = reshape(H,lx,ly);
        end
        if isStefan
            % Integral liquid depth equals s/L for a flat front. Only
            % compare before the analytical front reaches the right wall.
            s = 2*lambda*sqrt(Fo);
            if s < 1
                history.stefanFront(k) = s;
                if k > 1
                    history.frontError(k) = (history.meanFl(k)-s)/s;
                    Tex = p.Tm+dT*max(0,1-erf(x/(2*sqrt(Fo)))/erf(lambda));
                    errT = reshape(T,lx,ly)-Tex(:);
                    history.tempRMSE(k) = sqrt(mean(errT(:).^2))/dT;
                end
            end
        end
        if p.verbose && k > 1
            fprintf('%7d  %7.4f  %8.5f  %7.3f  %8.3f  %7.4f   %+.2e\n', ...
                cycle,Fo,history.meanFl(k),history.NuHot(k),history.NuCold(k), ...
                history.MaMax(k),history.energyErr(k));
        end
        if p.showPlots && ishandle(fig) && k > 1
            showFields(fig,p,x,y,reshape(T,lx,ly),front(:,:,k), ...
                reshape(ux,lx,ly),reshape(uy,lx,ly),front,history,k);
        end
        if cycle == lastCycle, break; end
        k = k+1;
    end

    % 4. COLLISION. Treat the rest population once and each pair once.
    % A plus subscript denotes the even part, a minus the odd part.
    % For f, split the Guo source into the same two parts as the collision.
    uDotF = uxF.*Fx + uyF.*Fy;
    fEq0 = t(1).*(rhoBar-1.5*rho_0.*uF2);
    df0 = -wFp.*(fIn(1,:,:)-fEq0) - (1-0.5*wFp)*3*t(1).*uDotF;
    fOut(1,:,:) = fIn(1,:,:) + (1-B).*df0;

    % gEq has zeroth moment H and first moment cp*(T-Tm)*u.
    % Store the latent part in the REST population. It cannot diffuse
    % directly from one cell to another or be advected as a passive scalar.
    gEq0 = H-sensible + t(1).*sensible.*(1-1.5.*u2);
    gOut(1,:,:) = gIn(1,:,:) - wGp.*(gIn(1,:,:)-gEq0);

    for i = [2 3 6 7]
        j = opp(i);
        % 4a. Hydrodynamic TRT with stationary partial bounce-back
        fp = 0.5.*(fIn(i,:,:)+fIn(j,:,:));
        fm = 0.5.*(fIn(i,:,:)-fIn(j,:,:));
        cu = 3.*(cx(i).*uxF + cy(i).*uyF);
        cF = 3.*(cx(i).*Fx + cy(i).*Fy);
        fEqP = t(i).*(rhoBar + rho_0.*(0.5.*cu.^2-1.5.*uF2));
        fEqM = t(i)*rho_0.*cu;
        Sp = t(i).*(cu.*cF - 3.*uDotF);
        Sm = t(i).*cF;
        fp = fp + (1-B).*(-wFp.*(fp-fEqP) + (1-0.5*wFp).*Sp);
        fm = fm + (1-B).*(-wFm.*(fm-fEqM) + (1-0.5*wFm).*Sm) - 2.*B.*fm;
        fOut(i,:,:) = fp+fm;
        fOut(j,:,:) = fp-fm;

        % 4b. Total-enthalpy TRT. Heat also conducts through solid cells.
        gp = 0.5.*(gIn(i,:,:)+gIn(j,:,:));
        gm = 0.5.*(gIn(i,:,:)-gIn(j,:,:));
        cuT = 3.*(cx(i).*ux + cy(i).*uy);
        gEqP = t(i).*sensible.*(1 + 0.5.*cuT.^2 - 1.5.*u2);
        gEqM = t(i).*sensible.*cuT;
        gp = gp-wGp.*(gp-gEqP);
        gm = gm-wGm.*(gm-gEqM);
        gOut(i,:,:) = gp+gm;
        gOut(j,:,:) = gp-gm;
    end

    % 5. STREAMING AND WALL CONDITIONS
    fIn = fOut(streamF);             % includes no-slip on all exterior walls
    gIn = gOut(streamG);             % includes insulated bottom and top
    % Halfway anti-bounce-back fixes the sensible temperature at each
    % side, including corner diagonals. Positive heat is directed right.
    gIn(east,1,:) = hotBC - gOut(west,1,:);
    gIn(west,end,:) = coldBC - gOut(east,end,:);
    qLeft = gIn(east,1,:) - gOut(west,1,:);
    qRight = gOut(east,end,:) - gIn(west,end,:);
    Qhot = Qhot + sum(qLeft(:));
    Qcold = Qcold + sum(qRight(:));
end

%% POSTPROCESSING
result.runtime = elapsed + toc(simulationTimer);
result.parameters = p;
result.lattice = struct('alpha',alpha,'nu',nu,'gBeta',gBeta,'Lh',Lh, ...
    'tauF',[tauFp tauFm],'tauG',[1/wGp tauGm],'steps',maxT);
result.x = x; result.y = y;
result.T = reshape(T,lx,ly); result.H = reshape(H,lx,ly);
result.fl = reshape(fl,lx,ly);
result.U = reshape(ux,lx,ly); result.V = reshape(uy,lx,ly);
result.pressure = cs2.*(reshape(rhoBar,lx,ly)-rho_0);
result.history = history;
result.fIn = fIn; result.gIn = gIn;  % same time level as the final fields
if lastCycle == maxT && max(history.MaMax)>0.1
    warning('Maximum sampled Mach number exceeds 0.1. Reduce UffLimit.');
end
if oneReport, return; end
result.flSnapshots = front;          % (:,:,k) is at history.Fo(k)
result.TSnapshots = Tsnap;
result.USnapshots = Usnap;
result.VSnapshots = Vsnap;
result.HSnapshots = Hsnap;
fprintf('Runtime: %.2f seconds\n',result.runtime);

%% SAVE SIMULATION RESULTS
r = result;

filename = sprintf('Ra_%g_Ste_%g_Pr_%g_Fo_%g_Grid_%d.mat', ...
    p.Ra, p.Ste, p.Pr, p.FoEnd, p.lx);

save(filename,'r');

fprintf('Results saved to %s\n',filename);

%%
if p.verbose && isStefan && isfinite(history.frontError(end))
    fprintf('Stefan s/L: computed %.6f, exact %.6f, error %+.3f%%, T RMSE/dT %.3g\n', ...
        history.meanFl(end),history.stefanFront(end), ...
        100*history.frontError(end),history.tempRMSE(end));
end
end

function [Fx,Fy] = bodyForce(T,fl,Tm,gBeta,rho_0)
% Add future body forces here BEFORE the half-step and TRT source split.
% Boussinesq force relative to Tm. The collision already accounts for B.
Fx = zeros(size(fl));
Fy = rho_0*gBeta.*(T-Tm);
end

function [sf,sg] = streamIndices(lx,ly,cx,cy,opp)
% The bulk map equals circshift on each direction plane. Replace incoming
% wall links once here instead of calling circshift at every time step.
a = reshape(1:9*lx*ly,9,lx,ly);
sf = zeros(size(a));
for i = 1:9
    sf(i,:,:) = circshift(a(i,:,:),[0,cx(i),cy(i)]);
end
sg = sf;
% No-slip at exterior walls reverses both components of each link.
sf([2 6 9],1,:)   = a(opp([2 6 9]),1,:);
sf([4 7 8],end,:) = a(opp([4 7 8]),end,:);
sf([3 6 7],:,1)   = a(opp([3 6 7]),:,1);
sf([5 8 9],:,end) = a(opp([5 8 9]),:,end);
% Thermal specular reflection reverses only cy. Side-wall values in the
% main loop take precedence at links crossing two exterior boundaries.
sg(3,:,1) = a(5,:,1);
sg(6,2:end,1) = a(9,1:end-1,1);
sg(7,1:end-1,1) = a(8,2:end,1);
sg(5,:,end) = a(3,:,end);
sg(9,2:end,end) = a(6,1:end-1,end);
sg(8,1:end-1,end) = a(7,2:end,end);
end

function p = checkInputs(p,options)
assert(isstruct(options) && isscalar(options),'Pass one options structure.');
keys = fieldnames(options);
for i = 1:numel(keys)
    name = keys{i};
    if ~isfield(p,name), error('Unknown option "%s".',name); end
    value = options.(name);
    assert((isnumeric(value)||islogical(value)) && isreal(value) && ...
        isscalar(value) && isfinite(value),'Options must be finite real scalars.');
    p.(name) = double(value);
end
assert(p.lx>=8 && p.lx==round(p.lx) && p.nReports>=1 && p.nReports==round(p.nReports), ...
       'Use integer lx >= 8 and integer nReports >= 1.');
assert(p.Ra>=0 && p.Ste>0 && p.Pr>0 && p.FoEnd>0 && p.UffLimit>0, ...
       'Ra must be nonnegative. Ste, Pr, FoEnd and UffLimit must be positive.');
assert(p.Thot>p.Tm && p.Tcold<=p.Tm,'Require Thot > Tm >= Tcold.');
assert(ismember(p.showPlots,[0 1]) && ismember(p.verbose,[0 1]), ...
       'Use true or false for showPlots and verbose.');
end

function showFields(fig,p,x,y,T,fl,U,V,front,h,k)
% The interface is the fl = 0.5 contour. Arrow lengths are rescaled
% at each frame so the direction is visible even early in the run.
set(0,'CurrentFigure',fig);
clf(fig);
colormap(interp1([0 .32 .64 1],[.08 .18 .32; .07 .51 .60; ...
    .96 .69 .28; 1 .94 .70],linspace(0,1,128)));
navy = [0.07 0.19 0.32]; teal = [0.02 0.50 0.54]; rust = [0.80 0.29 0.10];
hasFront = min(fl(:)) < 0.5 && max(fl(:)) > 0.5;

subplot(2,2,1)
imagesc(x,y,T.',[p.Tcold p.Thot]); axis xy equal tight; hold on
if hasFront, contour(x,y,fl.',[.5 .5],'w','LineWidth',1.4); end
colorbar; xlabel('x/L'); ylabel('y/L');
title(sprintf('Temperature at Fo = %.4f',h.Fo(k)));

subplot(2,2,2)
imagesc(x,y,fl.',[0 1]); axis xy equal tight; hold on
if hasFront, contour(x,y,fl.',[.5 .5],'w','LineWidth',1.4); end
ii = 1:max(1,round(p.lx/22)):p.lx;
if h.MaMax(k)>1e-10
    quiver(x(ii),y(ii),U(ii,ii).',V(ii,ii).',1.2,'Color',navy,'LineWidth',1);
end
colorbar; xlabel('x/L'); ylabel('y/L');
title(sprintf('Flow and liquid fraction (%.1f%%)',100*h.meanFl(k)));

subplot(2,2,3)
hold on
levels = unique(round(linspace(2,k,min(k-1,5))));
labels = {};
for j = levels
    field = front(:,:,j);
    if min(field(:))<.5 && max(field(:))>.5
        q = (j-1)/(k-1);
        contour(x,y,field.',[.5 .5],'LineColor',(1-q)*teal+q*rust,'LineWidth',1.8);
        labels{end+1} = sprintf('Fo %.3g',h.Fo(j)); %#ok<AGROW>
    end
end
axis equal; axis([0 1 0 1]); box on; grid on
xlabel('x/L'); ylabel('y/L'); title('Front position (f_l = 0.5)');
if ~isempty(labels), legend(labels,'Location','southeast'); end

subplot(2,2,4)
plot(h.Fo(1:k),h.meanFl(1:k),'-','Color',navy,'LineWidth',2); hold on
if isfinite(h.stefanFront(1))
    plot(h.Fo(1:k),h.stefanFront(1:k),'o','Color',rust,'MarkerSize',4);
    legend('LBM','Stefan solution','Location','southeast');
end
grid on; box on; xlim([0 p.FoEnd]); ylim([0 1]);
xlabel('Fourier number, Fo'); ylabel('Mean liquid fraction');
title(sprintf('Ra = %g, Pr = %g, Ste = %g',p.Ra,p.Pr,p.Ste));
drawnow
end

% IMPLEMENTATION NOTES AND SOURCES
% Ryan FYP Proposal Brief V2, sections 2, 3, 6 and 8. This first case
% has no electric field, charge, volume change or internal heat source.
% The parameters are illustrative, not a fit to a specific paraffin.
% He, Wang & Huang (2021), doi:10.3390/en14238090, Eqs. 34-39.
% Lu, Lei & Dai (2019), Int. J. Thermal Sciences 135, 17-29, optimal TRT.
% See also OpenLB, src/dynamics/advectionDiffusionDynamics.h, class
% TotalEnthalpyAdvectionDiffusionTRTdynamics, for the even/odd split.
% Guan & Novosselov (2019), doi:10.1016/j.jcp.2019.07.029, split forcing.
% Here a He-Luo constant-reference-density equilibrium is used for f.
% Guo, Zheng & Shi (2002), doi:10.1103/PhysRevE.65.046308.
% Bus, Besseling & Rohde (2025), doi:10.1002/fld.70001, Eqs. 25-29.
% Only the stationary reflection blend and wall treatment are used here.
% Huber et al. (2008), doi:10.1016/j.ijheatfluidflow.2008.05.002.
