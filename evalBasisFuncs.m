function M = evalBasisFuncs(d, invpwv, ntms, nf)
% evaluate basis functions
%
% the function/model to use could be an argument as well
%
% inputs:
%   d: vector of relative distances to centerline points
%       currently assuming this is a column vector
%   invpwv: reciprocal of pulse wave velocity in cycles/mm
%   ntms: number of times, evenly spaced from 0 to 2pi
%   nf: number of basis functions, different from ntms if the basis
%       functions are interpolated for plotting.
%
% output:
%   M: matrix returned by the model
%
% I'm creating a 2-d matrix of timeframes by centerline points (or maybe
% the other way around) and then reshaping it to a column vector, I think,
% before passing to the model

T = 2*pi;
npts = length(d);
tmat = repmat((1:ntms)*(T/ntms),npts,1) - repmat(T*invpwv*d,1,ntms);
M = SwedishModel(reshape(tmat,1,npts*ntms),nf);
