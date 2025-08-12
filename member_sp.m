function [dll,matH,coord_x,ir,irr,ird,Idx] = member_sp(nx, ny)
%
dx = 1.0;
dy = 1.0;
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% coord_x (nk, 2)                                                           % coord_x: 節点の(x,y)座標が格納された行列
% --->

%%%%% nx, nyから節点の(x,y)座標が格納された行列(coord_x)を生成
pp = 0;
for i=1:(ny+1)                              
    for j=1:i
        pp = pp + 1;
        coord_x(pp,1) = (j-1) * dx;
        coord_x(pp,2) = (i-1) * dy;
    end
end
clear pp;
coord_x =  1.0 * coord_x;
nk = size(coord_x,1);                                                       % nk: 節点の総数

%%%% irr(nm, 2)                                                 　　　　    % irr: 部材を構成する節点番号の組み合わせを格納した行列 

filename_ird = strcat('data\',num2str(nx),'_',num2str(ny),'_irr.dat');      % 各部材を構成する節点番号を読み取り
fid = fopen(filename_ird,'r');                                              
if fid ~= -1
    irr = fscanf(fid,'%i %i',[2 inf]);                                      
    irr = irr';
    fclose(fid);
    iFlag_create_irr = 0;
else
    iFlag_create_irr = 1;
end
 
if iFlag_create_irr == 1                                                    % データがない場合は, 作成
    irr = [2,3; 1,3];
    % for i=1:(nk-1)
    %     for j=(i+1):nk
    %         irr = [irr; i, j];
    %     end
    % end
end
nm = size(irr,1);                                                           % irrの行列の列数から部材の総数(nm)を求める
%
%%%% ird(nk, 2)                                                             % ird: 節点の自由度を格納した行列
ird = [0,0; 0,0; 1,1];
% ird = ones(nk,2);
% for j=1:(ny+1)                                                            % 固定された節点の自由度を0とする
%     pp = ((nx+1) * (j-1)) + 1;
%     ird(pp,:) = zeros(1,2);
%     clear pp
% end
nd = sum(sum(ird));                                                         % 節点の次元の総数を計算
%
ii = 0;                                                                     % 節点の次元に番号を付与, 自由度0の場合はnd+1を付与
for j=1:nk
    for k=1:2
        if ird(j,k) == 1
            ii = ii + 1;
            ird(j,k) = ii;
        else
            ird(j,k) = nd +1;
        end
    end
end
%
%%%% ir(nm, 4)                                                              % 部材を構成する節点の次元の番号が格納された行列 
ir = zeros(nm,4);
for i=1:nm
    for j=1:2
        ir(i,j)   = ird(irr(i,1), j);
        ir(i,j+2) = ird(irr(i,2), j); 
    end
end
%
%%%% matH(nd, nm)
dll = zeros(nm,1);
matH = sparse(zeros(nd+1,nm));                                              % betaが格納された行列(beta_1, beta_nm)
for i=1:nm
    j1 = irr(i,1);                                                          % 各部材を構成する節点の番号を格納
    j2 = irr(i,2);                                                          % 各部材を構成する節点の番号を格納
    dx = coord_x(j2,1) - coord_x(j1,1);                                     % 各部材を構成する節点のx座標の差
    dy = coord_x(j2,2) - coord_x(j1,2);                                     % 各部材を構成する節点のy座標の差
    dll(i) = norm([dx; dy], 2);                                             % 各部材を構成する節点同士のユークリッド距離を算出
    dir_cos(1) =-dx/dll(i);
    dir_cos(2) =-dy/dll(i);
    dir_cos(3) = dx/dll(i);
    dir_cos(4) = dy/dll(i);
    for j=1:4
        if abs(dir_cos(j)) < 10^(-16)
            dir_cos(j) = 0;
        end
        matH(ir(i,j),i) = dir_cos(j);                                       % 各部材を構成する節点の次元番号と部材番号, ?が格納された行列
    end
end
%
matH = matH(1:nd,:);                                                        % 自由度を持つ節点のみを抽出

if iFlag_create_irr == 1
    Ind.overlap = [];
    vec_xi = cell(2,1);
    vec_xj = cell(2,1);
    for i=1:(nm-1)
        for j=(i+1):nm
            iFlag_overlap = 0;
            if dll(i) > dll(j)
                i1 = i;
                i2 = j;
            else
                i1 = j;
                i2 = i;
            end
            if isempty(intersect(i1,Ind.overlap))
                for jj=1:2
                    vec_xi1{jj} = coord_x(irr(i1,jj),:)';
                    vec_xi2{jj} = coord_x(irr(i2,jj),:)';
                end
                vec_ai1 = vec_xi1{2} - vec_xi1{1};
                vec_coef = [-vec_ai1(2); vec_ai1(1)];
                for jj=1:2
                    res_line(jj) = abs(vec_coef' * (vec_xi2{jj} - vec_xi1{1}));
                end
                if sum(res_line) < 10^(-7)
                    for jj=1:2
                        if abs(vec_ai1(1)) > 10^(-4)
                            var_t(jj) = (vec_xi2{jj}(1) - vec_xi1{1}(1)) / vec_ai1(1);
                        else
                            var_t(jj) = (vec_xi2{jj}(2) - vec_xi1{1}(2)) / vec_ai1(2);
                        end
                    end
                    if (var_t(1) >= -10^(-8)) && (var_t(1) <= 1+10^(-8))
                        if (var_t(2) >= -10^(-8)) && (var_t(2) <= 1+10^(-8))
                            iFlag_overlap = 1;
                        end
                    end
                end
            end
            %
            if iFlag_overlap == 1
                Ind.overlap = [Ind.overlap; i1];
                iFlag_overlap = 0;
            end
        end
    end
    
    Ind.notoverlap = setdiff([1:nm]', Ind.overlap);
    
    irr  = irr(Ind.notoverlap,:);
    ir   = ir(Ind.notoverlap,:);
    dll  = dll(Ind.notoverlap,:);
    matH = matH(:,Ind.notoverlap);
    nm = size(irr,1);
    
    
    fid = fopen(filename_ird, 'w');
    for i=1:nm
        fprintf(fid, ' %g %g \n', irr(i,1), irr(i,2));
    end
    fclose(fid);
end


Idx.memb_node = cell(nk,1);
for j=1:nk
    [jj,jjj] = find(irr==j);
    Idx.memb_node{j} = sort(jj)';
end
 
Idx.free_node = [];
for j=1:nk
    if max(ird(j,:)) <= nd
        Idx.free_node = [Idx.free_node, j];
    end
end

