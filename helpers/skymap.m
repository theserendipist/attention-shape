function c = skymap(m)
% skymap — custom colormap fading from white to MATLAB blue ([0, 0.447, 0.741]).
%   skymap(M) returns an M-by-3 colormap matrix.
%   skymap, by itself, matches the current figure's colormap size.

if nargin < 1
   f = get(groot,'CurrentFigure');
   if isempty(f)
      m = size(get(groot,'DefaultFigureColormap'),1);
   else
      m = size(f.Colormap,1);
   end
end

r = (0:m-1)'/max(m-1,1);
c = 1-(1-[0, 447/1000, 741/1000]).*r;
