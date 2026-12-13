function c = fk_cell(m, xy)
%FK_CELL Valid cell of the areal model whose centre is nearest to the point xy = [x y] (km).
d2 = (m.cx - xy(1)).^2 + (m.cy - xy(2)).^2;
d2(~m.valid) = Inf;
[~, c] = min(d2);
end
