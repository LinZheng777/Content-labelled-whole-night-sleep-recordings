function save_figure_svg(figHandle, outFile)
    if nargin < 1 || isempty(figHandle)
        figHandle = gcf;
    end
    set(figHandle, 'Color', 'w');
    set(figHandle, 'Renderer', 'painters');  % 强制矢量渲染（SVG/PDF 都推荐）
    print(figHandle, outFile, '-dsvg');      % 直接写 svg
end

