function spt_ui_white(h, on)
%SPT_UI_WHITE  Put the app's chrome on a white background, for screenshots that go on a slide.
%
%   spt_ui_white(fig)          white
%   spt_ui_white(fig, false)   back to MATLAB's default grey
%
% WHY. uifigure defaults to 0.94 grey. On a white slide a screenshot of a panel then carries a
% grey frame around it that reads as part of the figure, and the eye sees the border before the
% data. This walks the window and whitens the CONTAINERS only.
%
% WHAT IT WILL NOT TOUCH, deliberately:
%   - buttons that carry a colour (Save is blue, Add site is amber, Adding is green). Those
%     colours are state, not decoration: whitening them loses the one cue that says add mode is
%     armed. A button whose colour is the default grey IS whitened.
%   - uitable BackgroundColor, which is an N x 3 striping matrix rather than one colour.
%   - any axes that is showing an image. A density map is drawn on black and the axes background
%     shows through wherever the image does not cover; white there puts a white L around the map.
%
% Every set is guarded: a release that drops a property should not take the window down with it.

if nargin < 2 || isempty(on), on = true; end
if isempty(h) || ~isgraphics(h), return; end
white = [1 1 1];
grey  = [0.94 0.94 0.94];
c     = tern_(on, white, grey);
axc   = tern_(on, white, white);     % axes default to white in both modes

walk(h);

    function walk(o)
        for k = 1:numel(o)
            n = o(k);
            if ~isgraphics(n), continue; end
            t = '';
            try, t = class(n); catch, end
            try
                if contains(t,'Figure')
                    n.Color = c;
                elseif contains(t,'Panel') || contains(t,'GridLayout') || contains(t,'Tab')
                    n.BackgroundColor = c;
                elseif contains(t,'Axes')
                    % an image-bearing axes keeps its own background
                    hasImg = false;
                    try, hasImg = ~isempty(findobj(n,'Type','image')); catch, end
                    if ~hasImg, n.Color = axc; end
                elseif contains(t,'Button') || contains(t,'StateButton')
                    bc = [];
                    try, bc = n.BackgroundColor; catch, end
                    if isnumeric(bc) && numel(bc)==3 && all(abs(bc-grey) < 0.03)
                        n.BackgroundColor = c;
                    end
                elseif contains(t,'CheckBox') || contains(t,'Label')
                    % no fill of their own; they sit on whatever is behind them
                end
            catch
            end
            try, ch = allchild(n); catch, ch = []; end
            if ~isempty(ch), walk(ch); end
        end
    end
end

function y = tern_(c, a, b), if c, y = a; else, y = b; end, end
