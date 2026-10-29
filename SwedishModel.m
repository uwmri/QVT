function M = SwedishModel(t, nf)
% evaluate basis functions for "times" t (where 2*pi is the period).
%
% inputs:
%   t: points at which to calculate the functions
%       we make this a row vector (can be passed as either)
%   nf: number of functions
%
% output:
%   M: matrix of function results
%       rows are the basis functions
%       columns correspond to the different arguments t
%       then if it's multiplied by a column vector, the rows in the
%       resulting column vector correspond to basis functions

[ nr, nc, np ] = size(t);
if np > 1 || (nr > 1 && nc > 1)
    throw(MException('SwedishModel:InavlidInput', ...
        'first argument must be a 1-d array'))
end
if nr > 1
    t = t';
end
ntms = length(t);
T = 2*pi;
tr = T/nf;
M = zeros(nf, ntms);
toff = (1:nf)'*tr;

tmat = abs(repmat(t,nf,1) - repmat(toff,1,ntms));
while any(tmat > T,"all")
    idx = find(tmat > pi);
    tmat(idx) = abs(tmat(idx) - T);
end
idx = find(tmat < tr);
M(idx) = 1 - toffset(idx)/tr;
