% function colorSeq = new_EncodeBases( seq )
% % new_EncodeSOLID
% 
%     % construct hash table for encoding
%     k = {'AT','CT','GT','TT',...
%         'AG', 'CG', 'GG', 'TG',...
%         'AC', 'CC', 'GC', 'TC',...
%         'AA', 'CA', 'GA', 'TA'};
%     v = {4,3,2,1,3,4,1,2,2,1,4,3,1,2,3,4};
%     coding = containers.Map(k,v);
% 
%     start = 1;
%     back = start + 1;
%     colorSeq = "";
%     while back <= strlength(seq)
%         curr_str = extractBetween(seq, start, back);
%         colorSeq = colorSeq + coding(curr_str);
%         start = start + 1;
%         back = start + 1;
%     end
% 
% end

function colorSeq = new_EncodeBases( seq )
% NEW_ENCODEBASES Converts a base sequence string (e.g., 'GATT') to a 
% color space string (e.g., '3422') based on a simple 1-to-1 mapping.
% This version is for standard 4-base sequencing chemistry.

    % --- 关键：定义符合你实验的单碱基 -> 单颜色映射 ---
    % 根据 channel2=T, channel3=G, channel4=A
    % A -> 4
    % T -> 2
    % G -> 3
    % C -> 1 (作为备用/默认，即使码本里没有)
    keys = {'A', 'T', 'G', 'C'};
    vals = {'4', '2', '3', '1'}; 
    coding = containers.Map(keys, vals);
    
    % 初始化输出字符串
    colorSeq = "";
    
    % --- 简单的逐字符转换逻辑 ---
    % 遍历输入序列中的每一个字符
    for i = 1:strlength(seq)
        % 获取当前碱基字符
        base = char(extract(seq, i));
        
        % 在字典中查找对应的颜色数字
        if isKey(coding, base)
            colorSeq = colorSeq + coding(base);
        else
            % 如果遇到不认识的碱基 (如 'N')，用 '0' 代替
            colorSeq = colorSeq + '0';
        end
    end
    
end
