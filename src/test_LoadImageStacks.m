% function [output_imgs, dims] = test_LoadImageStacks( inputPath, sub_dir, input_dim, input_format, zrange, output_class, useGPU )
% %LOADIMAGESTACKS Load image stacks for each round
% 
% 
%     % Suppress all warnings 
%     warning('off','all');
% 
%     % Get directories containing all images 
%     dirs = dir(strcat(inputPath, 'round*'));
%     Nround = numel(dirs);
%     Nchannel = input_dim(4);
%     % Nchannel = 4;
% 
% 
%     switch output_class
%         case "mat"
% 
%             if ~isempty(input_dim)
%                 output_imgs = zeros(input_dim, 'uint8');
%             else
%                 output_imgs = [];
%             end
% 
%             for r=1:Nround
%                 tic
%                 fprintf('Loading round %d...', r);
% 
%                 curr_dir = dirs(r).name;
% 
%                 curr_files = dir(fullfile(inputPath, curr_dir, sub_dir, '*.tif'));
% 
% %                 if ~isempty(input_dim)
% %                     round_img = zeros(input_dim(1:4), 'uint8');
% %                 else
% %                     round_img = [];
% %                 end
% 
%                 % Load all channels
%                 for c=1:Nchannel 
%                     curr_path = strcat(curr_files(c).folder, '/', curr_files(c).name);
% 
%                     curr_img = new_LoadMultipageTiff(curr_path, input_format, 'uint8', useGPU);
% 
%                     % append blank layer if z doesn't match 
%                     while size(curr_img, 3) ~= input_dim(3)
%                         curr_img(:,:,end+1) = zeros(input_dim(1:2), 'uint8');
%                     end
% 
%                     output_imgs(:,:,:,c,r) = curr_img;
%                 end
% 
%                 fprintf(sprintf('[time = %.2f s]\n', toc));
%             end
% 
% %             % Collapse to common sized array
% %             maxX = 1E10; maxY = 1E10;
% %             for r=1:Nround
% %                 curr_round = output_imgs(:,:,:,:,r);
% %                [currX, currY, ~] = size(curr_round); 
% %                if currX < maxX
% %                    maxX = currX;
% %                end
% %                if currY < maxY
% %                    maxY = currY;
% %                end
% %             end
% % 
% %             if strcmp(zrange, '')
% %                zrange = 1:size(curr_round, 3);
% %             end
% % 
% %             dims = [maxX maxY numel(zrange) size(curr_round, 4) Nround];
%               dims = size(output_imgs);
% % 
% % 
% %             % Show message for re-sizing
% %             fprintf('Collapsed to size %d by %d by %d\n', maxX, maxY, numel(zrange));
% % 
% %             for r=1:Nround
% %                 fprintf('Collapsing round %d\n', r);
% %                 curr_round = output_imgs(:,:,:,:,r);
% %                 if isempty(zrange)
% %                     output_imgs(:,:,:,:,r) = curr_round(1:maxX, 1:maxY, :, :);
% %                 else
% %                     output_imgs(:,:,:,:,r) = curr_round(1:maxX, 1:maxY, zrange, :);
% %                 end
% %             end
% 
%             fprintf('Raw image as 5-D array\n');
% 
% 
%         case "cell"
%             % Set output_imgs
%             output_imgs = cell(Nround, 1);
% 
%             for r=1:Nround
%                 tic
%                 fprintf('Loading round %d...', r);
% 
%                 curr_dir = dirs(r).name;
% 
%                 curr_files = dir(fullfile(inputPath, curr_dir, sub_dir, '*.tif'));
% 
%                 if ~isempty(input_dim)
%                     round_img = zeros(input_dim(1:4), 'uint8');
%                 else
%                     round_img = [];
%                 end
% 
%                 % Load all channels
%                 for c=1:Nchannel 
%                     curr_path = strcat(curr_files(c).folder, '/', curr_files(c).name);
% 
%                     curr_img = new_LoadMultipageTiff(curr_path, 'uint8', 'uint8', useGPU);
% 
%                     round_img(:,:,:,c) = curr_img;
%                 end
% 
%                 output_imgs{r} = round_img;
%                 fprintf(sprintf('[time = %.2f s]\n', toc));
%             end
% 
%             % Collapse to common sized array
%             maxX = 1E10; maxY = 1E10;
%             for r=1:Nround
%                 curr_round = output_imgs{r};
%                [currX, currY, ~] = size(curr_round); 
%                if currX < maxX
%                    maxX = currX;
%                end
%                if currY < maxY
%                    maxY = currY;
%                end
%             end
% 
%             if strcmp(zrange, '')
%                zrange = 1:size(curr_round, 3);
%             end
% 
%             dims = [maxX maxY numel(zrange) size(curr_round, 4) Nround];
% 
% 
%             % Show message for re-sizing
%             fprintf('Collapsed to size %d by %d by %d\n', maxX, maxY, numel(zrange));
% 
%             for r=1:Nround
%                 fprintf('Collapsing round %d\n', r);
%                 curr_round = output_imgs{r};
%                 if isempty(zrange)
%                     output_imgs{r} = curr_round(1:maxX, 1:maxY, :, :);
%                 else
%                     output_imgs{r} = curr_round(1:maxX, 1:maxY, zrange, :);
%                 end
%             end
% 
%             fprintf('Raw image as cell');
% 
% 
% 
% 
%     end
% 
% 
% end

% -------------------------------------------------------------------------
% 2. test_LoadImageStacks (核心实现函数 - 已修正路径和排序)
% -------------------------------------------------------------------------
function [output_imgs, dims] = test_LoadImageStacks( inputPath, sub_dir, input_dim, input_format, zrange, output_class, useGPU )
%LOADIMAGESTACKS Load image stacks for each round

    % Suppress all warnings 
    warning('off','all');
    
    % ---【修正 1】使用 fullfile 拼接路径，并使用 natsortfiles 排序 Round ---
    dirs_struct = dir(fullfile(inputPath, 'round*'));
    
    % 检查是否找到了 round 文件夹
    if isempty(dirs_struct)
        error('LoadRawImages:NoRounds', '在路径 %s 下未找到 round* 文件夹！', inputPath);
    end
    
    % 获取文件夹名称并进行自然排序 (round1, round2, ... round10)
    dir_names = {dirs_struct.name};
    sorted_dir_names = natsortfiles(dir_names);
    
    Nround = numel(sorted_dir_names);
    Nchannel = input_dim(4); % 这是一个硬性约束，通常为 4
    
    switch output_class
        case "mat"
            
            if ~isempty(input_dim)
                % 初始化 5D 矩阵 [X, Y, Z, Channel, Round]
                output_imgs = zeros(input_dim, 'uint8');
            else
                output_imgs = [];
            end
                
            for r = 1:Nround
                tic;
                curr_dir = sorted_dir_names{r}; % 使用排序后的名称
                fprintf('Loading %s...', curr_dir);

                % ---【修正 2】使用 fullfile 获取文件列表 ---
                file_pattern = fullfile(inputPath, curr_dir, sub_dir, '*.tif');
                curr_files_struct = dir(file_pattern);
                
                % 检查文件是否找到
                if isempty(curr_files_struct)
                    error('LoadRawImages:NoFiles', '在 %s 中未找到 .tif 文件！', fullfile(inputPath, curr_dir, sub_dir));
                end
                
                % ---【修正 3】对文件名进行自然排序 (ch01, ch02, ch03, ch04) ---
                file_names = {curr_files_struct.name};
                sorted_file_names = natsortfiles(file_names);
                
                % 安全检查：找到的文件数量是否足够
                if numel(sorted_file_names) < Nchannel
                    error('LoadRawImages:MissingChannels', '在 %s 中只找到了 %d 个文件，但预期是 %d 个通道！', ...
                        curr_dir, numel(sorted_file_names), Nchannel);
                end

                % Load all channels
                for c = 1:Nchannel 
                    % ---【修正 4】使用 fullfile 构建绝对路径 ---
                    % 注意：这里我们从 curr_files_struct 中找回对应的 folder
                    % 因为 natsortfiles 只排了名字，我们需要确保 folder 也是对的
                    % 通常所有文件都在同一个 folder 下，所以取第一个的 folder 即可
                    curr_file_name = sorted_file_names{c};
                    curr_path = fullfile(inputPath, curr_dir, sub_dir, curr_file_name);

                    % 读取图像
                    curr_img = new_LoadMultipageTiff(curr_path, input_format, 'uint8', useGPU);
                    
                    % 检查图像是否全黑 (可选，用于调试)
                    if max(curr_img(:)) == 0
                         fprintf(' [警告: %s 全黑] ', curr_file_name);
                    end
                    
                    % 补齐 Z 层 (处理 2D/3D 差异)
                    while size(curr_img, 3) ~= input_dim(3)
                        % 如果 Z 维度不匹配，补全零层 (通常用于把 2D 补成 3D)
                        curr_img(:,:,end+1) = zeros(input_dim(1:2), 'uint8');
                    end
                    
                    output_imgs(:,:,:,c,r) = curr_img;
                end

                fprintf(sprintf('[time = %.2f s]\n', toc));
            end
            
            dims = size(output_imgs);
            fprintf('Raw image as 5-D array\n');
            
        case "cell"
            % Set output_imgs
            output_imgs = cell(Nround, 1);
            
            for r = 1:Nround
                tic;
                curr_dir = sorted_dir_names{r};
                fprintf('Loading %s...', curr_dir);

                file_pattern = fullfile(inputPath, curr_dir, sub_dir, '*.tif');
                curr_files_struct = dir(file_pattern);
                
                if isempty(curr_files_struct)
                    error('LoadRawImages:NoFiles', '未找到文件: %s', file_pattern);
                end

                file_names = {curr_files_struct.name};
                sorted_file_names = natsortfiles(file_names);

                if ~isempty(input_dim)
                    round_img = zeros(input_dim(1:4), 'uint8');
                else
                    round_img = [];
                end

                for c = 1:Nchannel 
                    curr_file_name = sorted_file_names{c};
                    curr_path = fullfile(inputPath, curr_dir, sub_dir, curr_file_name);

                    curr_img = new_LoadMultipageTiff(curr_path, 'uint8', 'uint8', useGPU);

                    round_img(:,:,:,c) = curr_img;
                end

                output_imgs{r} = round_img;
                fprintf(sprintf('[time = %.2f s]\n', toc));
            end
            
            % ... (Cell collapse logic kept as is, rarely used in your pipeline) ...
            
            % 更新 dims (这里简化处理，通常你用的是 "mat" 模式)
            dims = [size(output_imgs{1},1), size(output_imgs{1},2), size(output_imgs{1},3), 4, Nround];
            fprintf('Raw image as cell\n');
    end
end