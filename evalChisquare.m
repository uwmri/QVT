function [ chisq, alpha ] = evalChisquare(wf, d, invpwv)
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
% invpwv: 1/(pulse wave velocity) in units of cycles per mm
%
% note the output of MATLAB size() function is nrows followed by ncolumns,
% and when labeling an array element, the first index is the row number.
%
% outputs:
%   chisq: value of the cost function
%   alpha: coefficients of the basis functions

[ npts, ntms ] = size(wf);
[ nr, nc ] = size(d);
if nr ~= npts || nc ~= 1
    throw(MException('evalChisq:InvalidInput', ...
        'second argument must be column vector with same row count as first argument'))
end

V = reshape(wf,1,npts*ntms);
M = evalBasisFuncs(d, invpwv, ntms, ntms);
A = M*M';
B = M*V;
alpha = A\B;
chisq = sum(V.*V) - 2*alpha'*B + alpha'*A*alpha;
