function blk = v4_pool_skip(P, session)
% V4_POOL_SKIP  block numbers of a recording that P.pool_skip_blocks leaves out of the pooled stimulus responses ([] = none)
blk = [];
if ~isfield(P, 'pool_skip_blocks') || isempty(P.pool_skip_blocks); return; end
m = strcmp(P.pool_skip_blocks(:, 1), session);
blk = reshape([P.pool_skip_blocks{m, 2}], 1, []);
end
