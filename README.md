# Paint.NET Perspective Corrector

Compute Paint.NET Rotate/Zoom slider values from four corner points of a distorted rectangle.

**Live app:** https://stamselberg.github.io/perspective-corrector-app/main.html

## Usage

1. Enter image dimensions (W × H in pixels).
2. Enter the four corner coordinates of the painting (TL, TR, BR, BL).
3. Click **Calculate Parameters**.
4. Enter the resulting Roll, Tilt Direction, and Tilt Angle into Paint.NET's Effects → Rotate/Zoom.

## How it works

The solver finds Paint.NET correction parameters (roll, tiltDir, tiltAngle) that make the distorted quadrilateral axis-aligned when run through Paint.NET's inverse transform. It uses a homography decomposition for an initial estimate, then refines with Nelder-Mead optimization.

## Development

```
npm install
npm test
npm run format
```
