function draw_cs_ini(coord_x,irr,af,nx,ny)
%
figure;
clf reset;
hold on;
axis equal
axis off;
%
nm = size(irr,1);
for i=1:nm
    j1 = irr(i,1);
    j2 = irr(i,2);
    mem0(1,:,i) = coord_x(j1,:);
    mem0(2,:,i) = coord_x(j2,:);
end
%
af = 0.1 * af / (max(af) / 10);

for i=1:nm
    if af(i) > 1.0*10^(-4)
        plot(mem0(:,1,i), mem0(:,2,i), 'b-', 'LineWidth',af(i));
    elseif af(i) < -10^(-4)
        plot(mem0(:,1,i), mem0(:,2,i), 'r-', 'LineWidth',-af(i));
    end
    hold on;
end

for j=1:size(coord_x,1)
    plot(coord_x(j,1), coord_x(j,2), 'ok',...
        'MarkerFaceColor', 'w', 'MarkerSize',10);
end

plot(coord_x(1,1), coord_x(1,2), 'ok',...                                   % 固定された左下の節点を黒丸で描写
    'MarkerFaceColor', 'k', 'MarkerSize',10);
plot(coord_x((nx+1)*ny+1,1), coord_x(((nx+1)*ny+1),2), 'ok',...
    'MarkerFaceColor', 'k', 'MarkerSize',10);                               % 固定された左上の節点を黒丸で描写

axis equal;
hold off;
