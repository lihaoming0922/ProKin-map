% function obj = new_LocalRegistration( obj, varargin )
% %LocalRegistration is used to do local (non-rigid) registration for images
% %in all rounds
% %   -----IO-----
% %   registeredImages: input mat with image stacks for all rounds 
% 
%     % Input parser
%     p = inputParser;
%     % Defaults
%     defaultRef = 1;
%     defaultMethod = "max";
%     defaultIter = 60;
%     defaultAFS = 1;
% 
%     addOptional(p,'ref_round',defaultRef);
%     addOptional(p,'Method',defaultMethod);
%     addParameter(p,'Iterations',defaultIter);
%     addParameter(p,'AccumulatedFieldSmoothing',defaultAFS);
% 
%     parse(p, varargin{:});
% 
%     %p.Results
% 
%     % Function 
%     if p.Results.Method == "max"
%         ref_og = max(obj.gpuImages(:,:,:,:,p.Results.ref_round), [], 4);
%     else
%         ref_og = sum(obj.gpuImages(:,:,:,:,p.Results.ref_round) / 4, 4);
%     end
% 
%     for r=1:obj.Nround
%         tic
%         if r ~= p.Results.ref_round
% 
%             fprintf(sprintf("Round %d vs. Round %d...", r, p.Results.ref_round));
% 
%             if p.Results.Method == "max"
%                 curr_og = max(obj.gpuImages(:,:,:,:,r), [], 4);
%             else
%                 curr_og = sum(obj.gpuImages(:,:,:,:,r) / 4, 4);
%             end
% 
%             pyd_level = floor(log2(obj.dimZ)); 
% 
%             % Non-rigid registration
%             [D, ~] = imregdemons(curr_og, ref_og, p.Results.Iterations, ...
%                 'PyramidLevels', pyd_level, ...
%                 'AccumulatedFieldSmoothing', p.Results.AccumulatedFieldSmoothing, ...
%                 'DisplayWaitbar', false);
% 
%             if obj.useGPU
%                 d = gather(D);
%             else
%                 d = D;
%             end
% 
%             % Apply displacement field on each channel
%             for c=1:obj.Nchannel
%                 obj.registeredImages(:,:,:,c,r) = imwarp(obj.registeredImages(:,:,:,c,r), d);
%             end
% 
%         end
%         fprintf(sprintf('[time = %.2f s]\n', toc));
%     end 
% 
%     if obj.useGPU
%         obj.gpuImages = gpuArray(obj.registeredImages);
%     else
%         obj.gpuImages = obj.registeredImages;
%     end
% 
% end

function obj = new_LocalRegistration( obj, varargin )
% =========================================================================
% new_LocalRegistration
% =========================================================================
% Performs local (non-rigid) registration for images in all rounds against
% a reference round using the Demons algorithm.
%
% MODIFIED v2.1: 
%   - Handles both 2D (Z=1) and 3D (Z>1) data gracefully.
%   - Fixes 'PyramidLevels' error for 2D data.
%   - Fixes 'imwarp' dimension mismatch error for 2D data.
%   - Corrects 'if/end' block syntax.
% =========================================================================

    % --- Input Parser: Set up optional parameters and their defaults ---
    p = inputParser;
    defaultRef = 1;
    defaultMethod = "max";
    defaultIter = 60;
    defaultAFS = 1;

    addOptional(p, 'ref_round', defaultRef);
    addOptional(p, 'Method', defaultMethod);
    addParameter(p, 'Iterations', defaultIter);
    addParameter(p, 'AccumulatedFieldSmoothing', defaultAFS);

    parse(p, varargin{:});

    fprintf('==== Local (Non-rigid) Registration ====\n');

    % --- Step 1: Create the reference image projection ---
    % Project along the channel dimension to create a single reference image.
    % This is done once outside the loop for efficiency.
    if strcmp(p.Results.Method, "max")
        ref_proj_3d = max(obj.registeredImages(:,:,:,:,p.Results.ref_round), [], 4);
    else
        ref_proj_3d = sum(obj.registeredImages(:,:,:,:,p.Results.ref_round) / obj.Nchannel, 4);
    end

    % --- Step 2: Loop through all rounds to align them to the reference ---
    for r = 1:obj.Nround
        tic;
        
        % --- Skip the reference round itself ---
        if r == p.Results.ref_round
            fprintf('Round %d is the reference, skipping registration. [time = %.2f s]\n', r, toc);
            % Ensure gpuImages is up-to-date for the reference round
            if obj.useGPU
                obj.gpuImages(:,:,:,:,r) = gpuArray(obj.registeredImages(:,:,:,:,r));
            else
                obj.gpuImages(:,:,:,:,r) = obj.registeredImages(:,:,:,:,r);
            end
            continue; % Move to the next round
        end
            
        fprintf(sprintf("Aligning Round %d vs. Round %d...", r, p.Results.ref_round));
        
        % --- Create the moving image projection for the current round ---
        if strcmp(p.Results.Method, "max")
            mov_proj_3d = max(obj.registeredImages(:,:,:,:,r), [], 4);
        else
            mov_proj_3d = sum(obj.registeredImages(:,:,:,:,r) / obj.Nchannel, 4);
        end
        
        % =================================================================
        % --- Core Logic: Dimensionality-aware Registration             ---
        % =================================================================
        
        if obj.dimZ == 1
            % --- 2D Data Processing Path ---
            
            % 1. Set PyramidLevels to a standard value for 2D images.
            pyd_level = 3;
            
            % 2. Squeeze the 3D projections (HxWx1) into 2D matrices (HxW).
            ref_proj_2d = squeeze(ref_proj_3d);
            mov_proj_2d = squeeze(mov_proj_3d);

            % 3. Call imregdemons with 2D data. It will return a 2D displacement field (HxWx2).
            D_2d = []; % Initialize
            if obj.useGPU
                [D_2d, ~] = imregdemons(gpuArray(mov_proj_2d), gpuArray(ref_proj_2d), p.Results.Iterations, ...
                    'PyramidLevels', pyd_level, 'AccumulatedFieldSmoothing', p.Results.AccumulatedFieldSmoothing, 'DisplayWaitbar', false);
            else
                 [D_2d, ~] = imregdemons(mov_proj_2d, ref_proj_2d, p.Results.Iterations, ...
                    'PyramidLevels', pyd_level, 'AccumulatedFieldSmoothing', p.Results.AccumulatedFieldSmoothing, 'DisplayWaitbar', false);
            end
            
            % 4. Apply the 2D displacement field to each channel of the current round.
            if obj.useGPU
                d_field_2d = gather(D_2d);
            else
                d_field_2d = D_2d;
            end
            
            fprintf(' Applying 2D displacement field...');
            for c = 1:obj.Nchannel
                % Get the single-channel HxWx1 slice
                channel_slice_3d = obj.registeredImages(:,:,:,c,r);
                % Squeeze it to a 2D HxW image
                channel_slice_2d = squeeze(channel_slice_3d);
                
                % **Correct Usage**: Apply 2D field to 2D image
                warped_slice_2d = imwarp(channel_slice_2d, d_field_2d);
                
                % Write the warped 2D result back to the 5D matrix's Z=1 slice
                obj.registeredImages(:,:,1,c,r) = warped_slice_2d;
            end
            
        else
            % --- 3D Data Processing Path (Original Logic) ---
            
            % 1. Calculate PyramidLevels based on the Z-dimension.
            pyd_level = floor(log2(obj.dimZ));
            if pyd_level < 1; pyd_level = 1; end % Ensure at least one level
            
            % 2. Call imregdemons with 3D data. It will return a 3D displacement field (HxWxZx3).
            d_field_3d = []; % Initialize
            if obj.useGPU
                [d_field_3d, ~] = imregdemons(gpuArray(mov_proj_3d), gpuArray(ref_proj_3d), p.Results.Iterations, ...
                    'PyramidLevels', pyd_level, 'AccumulatedFieldSmoothing', p.Results.AccumulatedFieldSmoothing, 'DisplayWaitbar', false);
                 d_field_3d = gather(d_field_3d);
            else
                 [d_field_3d, ~] = imregdemons(mov_proj_3d, ref_proj_3d, p.Results.Iterations, ...
                    'PyramidLevels', pyd_level, 'AccumulatedFieldSmoothing', p.Results.AccumulatedFieldSmoothing, 'DisplayWaitbar', false);
            end

            % 3. Apply the 3D displacement field to each channel.
            fprintf(' Applying 3D displacement field...');
            for c = 1:obj.Nchannel
                % **Correct Usage**: Apply 3D field to 3D image volume
                obj.registeredImages(:,:,:,c,r) = imwarp(obj.registeredImages(:,:,:,c,r), d_field_3d);
            end
        end
        % --- End of Dimensionality-aware Logic ---
        
        fprintf(sprintf(' Done. [time = %.2f s]\n', toc));
        
        % --- Sync gpuImages with the newly registered data for the current round ---
        if obj.useGPU
            obj.gpuImages(:,:,:,:,r) = gpuArray(obj.registeredImages(:,:,:,:,r));
        else
            obj.gpuImages(:,:,:,:,r) = obj.registeredImages(:,:,:,:,r);
        end

    end % End of loop `for r = 1:obj.Nround`

    % --- Final Sync (optional but good practice) ---
    % After all rounds are processed, ensure the main gpuImages property reflects the final state.
    if obj.useGPU
        obj.gpuImages = gpuArray(obj.registeredImages);
    else
        obj.gpuImages = obj.registeredImages;
    end

    fprintf('==== Local Registration Finished ====\n');
    
end % End of function `new_LocalRegistration`
