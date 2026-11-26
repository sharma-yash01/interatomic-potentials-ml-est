#!/usr/bin/env python3
"""Render SiC MD previews; native LAMMPS dumps remain the OVITO trajectories."""
from pathlib import Path
import argparse
import json
import sys
import traceback

import numpy as np
from ase.io import read

ROOT = Path(__file__).resolve().parents[1]


def render_case(folder, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import imageio.v2 as imageio
    import imageio_ffmpeg
    import os
    os.environ['IMAGEIO_FFMPEG_EXE'] = imageio_ffmpeg.get_ffmpeg_exe()
    frames = read(folder / 'trajectory.xyz', index=':')
    selected = frames[::max(1, len(frames) // 160)]
    if selected[-1] is not frames[-1]:
        selected.append(frames[-1])
    output = folder / 'preview.mp4'
    fig = plt.figure(figsize=(6.4, 4.8), dpi=100)
    ax = fig.add_subplot(111, projection='3d')
    try:
        with imageio.get_writer(output, fps=20, codec='libx264', pixelformat='yuv420p', macro_block_size=16) as video:
            for frame in selected:
                frame.wrap()
                ax.clear()
                symbols = np.array(frame.get_chemical_symbols())
                for symbol, color, size in [('Si', '#bf8b32', 55), ('C', '#3c536d', 30)]:
                    positions = frame.positions[symbols == symbol]
                    ax.scatter(*positions.T, color=color, s=size, label=symbol, depthshade=True)
                corners = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)])
                vertices = corners @ frame.cell.array
                for i in range(8):
                    for j in range(i + 1, 8):
                        if np.count_nonzero(corners[i] - corners[j]) == 1:
                            ax.plot(*vertices[[i, j]].T, color='#89949b', linewidth=0.6)
                low, high = vertices.min(axis=0), vertices.max(axis=0)
                center = (low + high) / 2
                span = float((high - low).max())
                for setter, coordinate in zip([ax.set_xlim, ax.set_ylim, ax.set_zlim], center):
                    setter(coordinate - .55 * span, coordinate + .55 * span)
                ax.set_box_aspect((1, 1, 1))
                ax.view_init(elev=22, azim=35)
                ax.set_xlabel('x (Å)'); ax.set_ylabel('y (Å)'); ax.set_zlabel('z (Å)')
                ax.set_title(f'{title}\nNVE time {frame.info["time_ps"]:.2f} ps; {frame.info["temperature_K"]:.0f} K', fontsize=10)
                ax.legend(loc='upper left')
                fig.tight_layout()
                fig.canvas.draw()
                rgb = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()
                video.append_data(rgb)
                if frame is selected[0]:
                    imageio.imwrite(folder / 'preview-first-frame.png', rgb)
    finally:
        plt.close(fig)
    return {'state': 'completed', 'video': str(output), 'frames': len(selected), 'fps': 20}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-directory', type=Path, required=True)
    parser.add_argument('--video-site', type=Path, required=True)
    args = parser.parse_args()
    sys.path.append(str(args.video_site.resolve()))
    run = (ROOT / args.run_directory).resolve()
    summary = json.loads((run / 'summary.json').read_text())
    results = []
    for case in summary['cases']:
        try:
            results.append({'case': case['id'], **render_case(run / case['id'] / 'nve', 'Scratch MACE, epoch 443 | ' + case['id'])})
        except Exception as error:
            results.append({'case': case['id'], 'state': 'failed', 'error': str(error), 'traceback': traceback.format_exc()})
    (run / 'visualizations.json').write_text(json.dumps(results, indent=2) + '\n')
    print(json.dumps(results, indent=2), flush=True)


if __name__ == '__main__':
    main()
