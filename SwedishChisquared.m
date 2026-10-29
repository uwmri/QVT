function [ chisq, wfmodel ] = SwedishChisquared(wf, d, invpwv)
% compute chisquared for measured flow waveforms and a particular (inverse) 
% pulse wave velocity. In this case the model function is from Cecelia's
% paper.
%
% inputs:
% wf: scaled velocities
%   dimensions npts x ntimes 
%   rows are the centerline points 
%   columns are the time frames 
% d: 
%   column vector, height npts 
%   contains the distance along the vessel from an arbitrary origin, in mm
% invpwv: 1/(pulse wave velocity) in units of mm per cardiac period
%   ( should it be mm per ((cardiac period)/(2pi)) ?? )
%
% note the output of MATLAB size() function is nrows followed by ncolumns,
% and when labeling an array element, the first index is the row number.
%
% outputs:
% chisq: value of the cost function
% wfmodel: velocities computed based on the fit
%   dimensions npts x 400 
%   rows are the centerline points 
%   columns are the time frames

[ npts, ntms ] = size(wf);
ntminterp = 400;
tvec = (1:ntms)*(2*pi/ntms);
tvecinterp 

% initialize basis functions
% basis functions don't depend on whether I do the rescaling
BasFuncSweden = zeros(ntms,npts,ntms);
% BasFuncSwedeInterp = zeros(ntms,npts,ntminterp);
for idxbasfunc = 1:ntms
    for idxpt = 1:npts
        % seems like there's an easier MATLAB-way to do this
        tctr = tvec(idxbasfunc) + d(idxpt)*inversepwv(idxv);
        BasFuncSweden(idxbasfunc,idxpt,:) = trianglebasisfunc(tvec, tctr, tres);
        % BasFuncSwedeInterp(idxbasfunc,idxpt,:) = trianglebasisfunc(tvecinterp, tctr, tres);
    end
end
bfreshape = reshape(BasFuncSweden,ntms,npts*ntms);
A = bfreshape*bfreshape';

% we will do both unscaled and scaled calculations in the same loop 
Bnoscale = zeros(ntms,1);
Bscaledfit = zeros(ntms,1);
[ wfscalefactors, wfoffsets ] = std(wf,0,2);
% is there a better way to do this?
% we calculate both B vectors in the same loop
for idxbasfunc = 1:ntms
    for idxpt = 1:npts
        for idxtm = 1:ntms
            Bnoscale(idxbasfunc) = Bnoscale(idxbasfunc) + ...
                wf(idxpt,idxtm)*BasFuncSweden(idxbasfunc,idxpt,idxtm);
            Bscaledfit(idxbasfunc) = Bscaledfit(idxbasfunc) ...
                + (wf(idxpt,idxtm) - wfoffsets(idxpt))/wfscalefactors(idxpt) ...
                *BasFuncSweden(idxbasfunc,idxpt,idxtm);
        end
    end
    % I tried this but forgot to reshape the basis function matrix
    % B(idxbasfunc) = squeeze(sum(wf.*BasFuncSwedenNoScale(:,:,idxbasfunc),'all'));
end

wfnoscalemod = A\Bnoscale;
wfscaledfit = A\Bscaledfit;
chisqnoscale = 0;
chisqscaledfit = 0;
for idxpt = 1:npts
    toffset = d(idxpt)*inversepwv(idxv);

    ynoscale = zeros(1,ntminterp);
    yscaledfit = zeros(1,ntminterp);
    for idxfun = 1:ntms
        f = trianglebasisfunc(tvecinterp,tvec(idxfun)+toffset,tres);
        ynoscale = ynoscale + f*wfnoscalemod(idxfun);
        yscaledfit = yscaledfit + f*wfscaledfit(idxfun);
    end
    swedenNoScaleWaveforms(idxv,idxpt,:) = ynoscale;
    swedenScaledFitWaveforms(idxv,idxpt,:) ...
        = wfscalefactors(idxpt)*yscaledfit + wfoffsets(idxpt);

    % repeat for calculating chi squared
    ynoscale = zeros(1,ntms);
    yscaledfit = zeros(1,ntms);
    for idxfun = 1:ntms % because ntms is also the number of basis functions
        f = trianglebasisfunc(tvec,tvec(idxfun)+toffset,tres);
        ynoscale = ynoscale + f*wfnoscalemod(idxfun);
        yscaledfit = yscaledfit + f*wfscaledfit(idxfun);
    end
    chisqnoscale = chisqnoscale + sum((ynoscale - wf(idxpt,:)).^2);
    chisqscaledfit = chisqscaledfit + sum((wf(idxpt,:) ...
        - (yscaledfit*wfscalefactors(idxpt) + wfoffsets(idxpt))).^2);
end
swedenNoScaleChisq(idxv) = chisqnoscale;
swedenScaledFitChisq(idxv) = chisqscaledfit;


function y = trianglebasisfunc(tvec, tctr, tr)
% arguments are a vector of times, the "center time" for this basis
% function, and resolution tr
% assume tvec = (1:n)*some_factor so that period = tvec(end)

y = zeros(size(tvec));
T = tvec(end);
toffset = abs(tvec - tctr);
while true
    idxwrap = find(toffset > T/2);
    if isempty(idxwrap) ; break ; end
    toffset(idxwrap) = abs(toffset(idxwrap) - T);
end
idx = find(toffset < tr);
y(idx) = 1 - toffset(idx)/tr;


