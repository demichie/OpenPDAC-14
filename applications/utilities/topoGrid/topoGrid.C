/*---------------------------------------------------------------------------* \
License
    This file is part of OpenPDAC.

    OpenPDAC is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenPDAC is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenPDAC.  If not, see <http://www.gnu.org/licenses/>.

Application
    topoGrid

Description
    Deform a mesh from an ESRI ASCII raster and optionally smooth it.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "fvMesh.H"
#include "vector.H"
#include "pointFields.H"
#include "surfaceFields.H"
#include "volFields.H"
#include "RectangularMatrix.H"
#include <algorithm>
#include <fstream>
#include <sstream>
#include "IOstreams.H"
#include <cstring>
#include "Pstream.H"
#include "tetPointRef.H"
#include "polyMeshTetDecomposition.H"
#include "OFstream.H"
#include "polyMeshCheck.H"
#include "syncTools.H"
#include "processorPolyPatch.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// =========================================================================

// Parse and validate before deforming the mesh. Keep numerical controls
// separate from the targets and from the geometry of the reference mesh.
struct SmoothingControls
{
    bool enabled;
    label maxIterations, protectedLayers, laplacianFrequency;
    scalar maxNonOrthogonality, maxSkewness, edgeVariation, volumeVariation;
    scalar rotationAngle, rotationThreshold, laplacianRelaxation, skewnessRelaxation;
    word sizeLimiter;

    explicit SmoothingControls(const dictionary& topo)
    {
        if (topo.found("smoothing") && !topo.isDict("smoothing"))
        {
            FatalIOErrorInFunction(topo)
                << "Expected a smoothing dictionary, e.g. smoothing { enabled true; }"
                << exit(FatalIOError);
        }
        const dictionary& s = topo.subOrEmptyDict("smoothing");
        if (s.found("advanced") && !s.isDict("advanced"))
        {
            FatalIOErrorInFunction(s)
                << "Expected a dictionary for smoothing.advanced"
                << exit(FatalIOError);
        }
        const dictionary& a = s.subOrEmptyDict("advanced");
        checkKeys(s, {"enabled", "maxIterations", "protectedLayers",
            "maxNonOrthogonality", "maxSkewness", "maxEdgeVariation",
            "maxVolumeVariation", "advanced"});
        checkKeys(a, {"rotationAngle", "rotationThreshold", "laplacianFrequency",
            "laplacianRelaxation", "skewnessRelaxation", "sizeLimiter"});

        enabled = s.lookupOrDefault<Switch>("enabled", false);
        maxIterations = s.lookupOrDefault<label>("maxIterations", 3000);
        maxNonOrthogonality = s.lookupOrDefault<scalar>("maxNonOrthogonality", 35);
        maxSkewness = s.lookupOrDefault<scalar>("maxSkewness", 0.8);
        edgeVariation = s.lookupOrDefault<scalar>("maxEdgeVariation", 0.25);
        volumeVariation = s.lookupOrDefault<scalar>("maxVolumeVariation", 0.30);
        protectedLayers = s.lookupOrDefault<label>("protectedLayers", 2);

        rotationAngle = a.lookupOrDefault<scalar>("rotationAngle", 0.1);
        rotationThreshold = a.lookupOrDefault<scalar>
        (
            "rotationThreshold", max(0.0, maxNonOrthogonality - 5)
        );
        laplacianFrequency = a.lookupOrDefault<label>("laplacianFrequency", 20);
        laplacianRelaxation = a.lookupOrDefault<scalar>("laplacianRelaxation", 0.05);
        skewnessRelaxation = a.lookupOrDefault<scalar>("skewnessRelaxation", 0.02);
        sizeLimiter = a.lookupOrDefault<word>("sizeLimiter", "local");

        if (maxIterations < 0 || protectedLayers < 0
         || !(maxNonOrthogonality >= 0 && maxNonOrthogonality <= 180)
         || !(maxSkewness >= 0))
        {
            FatalIOErrorInFunction(s)
                << "Expected non-negative maxIterations, protectedLayers and "
                << "maxSkewness, and maxNonOrthogonality in [0,180]"
                << exit(FatalIOError);
        }
        if (!(edgeVariation >= 0 && edgeVariation < 1
           && volumeVariation >= 0 && volumeVariation < 1))
        {
            FatalIOErrorInFunction(s)
                << "maxEdgeVariation and maxVolumeVariation must be in [0,1)"
                << exit(FatalIOError);
        }
        if (!(rotationAngle > 0 && rotationAngle <= 180
           && rotationThreshold >= 0 && rotationThreshold <= 180)
         || laplacianFrequency < 0
         || !(laplacianRelaxation > 0 && laplacianRelaxation <= 1
           && skewnessRelaxation > 0 && skewnessRelaxation <= 1))
        {
            FatalIOErrorInFunction(a)
                << "Expected rotationAngle in (0,180], rotationThreshold in [0,180], "
                << "non-negative laplacianFrequency and relaxations in (0,1]"
                << exit(FatalIOError);
        }
        if (sizeLimiter != "local" && sizeLimiter != "continuous" && sizeLimiter != "hybrid")
        {
            FatalIOErrorInFunction(a)
                << "sizeLimiter must be local, continuous or hybrid"
                << exit(FatalIOError);
        }
    }

    static void checkKeys(const dictionary& dict, const wordList& allowed)
    {
        const wordList keys(dict.toc());
        forAll(keys, i)
        {
            if (findIndex(allowed, keys[i]) < 0)
            {
                FatalIOErrorInFunction(dict)
                    << "Unknown smoothing entry " << keys[i]
                    << ". Expected one of " << allowed << exit(FatalIOError);
            }
        }
    }
};

// Number of processor contributions to each shared point.
labelList countProcessorsPerMeshPoint(const fvMesh& mesh)
{
    labelList nProcsPerPoint(mesh.nPoints(), 1);

    syncTools::syncPointList(mesh, nProcsPerPoint, plusEqOp<label>(), 0);

    return nProcsPerPoint;
}


tmp<pointField> getCentroidalTargetPoints(const fvMesh& mesh)
{
    vectorField sumCellCentres(mesh.nPoints(), vector::zero);
    labelField localCellCounts(mesh.nPoints(), 0);

    forAll(mesh.points(), pointI)
    {
        const labelList& pCells = mesh.pointCells(pointI);
        forAll(pCells, i)
        {
            sumCellCentres[pointI] += mesh.cellCentres()[pCells[i]];
            localCellCounts[pointI] += 1;
        }
    }

    // Average over all cells adjacent to a shared point, across ranks.
    syncTools::syncPointList(
        mesh, sumCellCentres, plusEqOp<vector>(), vector::zero);
    syncTools::syncPointList(mesh, localCellCounts, plusEqOp<label>(), 0);

    tmp<pointField> tTargetPoints(new pointField(mesh.points().size()));
    pointField& targetPoints = tTargetPoints.ref();

    forAll(targetPoints, pointI)
    {
        if (localCellCounts[pointI] > VSMALL)
        {
            targetPoints[pointI] =
                sumCellCentres[pointI] / localCellCounts[pointI];
        }
        else
        {
            targetPoints[pointI] = mesh.points()[pointI];
        }
    }
    return tTargetPoints;
}


// =========================================================================
// Local geometric indicators for both smoothing steps. Validate the final
// mesh separately with checkMesh -allGeometry -allTopology.
// =========================================================================

label countConcaveCellsSimple(const fvMesh& mesh, const scalar concavityTol,
                              boolList* flags = nullptr)
{
    const cellList& cells = mesh.cells();
    const vectorField& faceAreas = mesh.faceAreas();
    const vectorField& faceCentres = mesh.faceCentres();
    const labelUList& owner = mesh.faceOwner();

    label localConcave = 0;

    forAll(cells, cellI)
    {
        const cell& c = cells[cellI];
        bool isConcave = false;

        forAll(c, i)
        {
            const label faceI = c[i];
            vector n = faceAreas[faceI];

            // faceAreas are oriented out of the owner cell.  Reverse them
            // when this cell sees the face as a neighbour-side face.
            if (owner[faceI] != cellI)
            {
                n = -n;
            }

            const scalar nMag = mag(n);
            if (nMag <= VSMALL)
            {
                continue;
            }
            n /= nMag;

            const point& fCi = faceCentres[faceI];

            forAll(c, j)
            {
                if (j == i)
                {
                    continue;
                }

                const label otherFaceI = c[j];
                const vector v = faceCentres[otherFaceI] - fCi;

                if ((v & n) > concavityTol)
                {
                    isConcave = true;
                    break;
                }
            }

            if (isConcave)
            {
                break;
            }
        }

        if (isConcave)
        {
            if (flags) (*flags)[cellI] = true;
            ++localConcave;
        }
    }

    reduce(localConcave, sumOp<label>());
    return localConcave;
}


// Seed all vertices of cells touching a critical face, including both
// sides of a processor interface. Also treat isolated concavities locally.
static scalarField localLaplacianWeights
(
    const fvMesh& mesh,
    const scalarField& ortho,
    const scalar thresholdCos,
    const scalar tolerance,
    const label layers,
    const scalar decay
)
{
    boolList seed(mesh.nCells(), false);
    countConcaveCellsSimple(mesh, tolerance, &seed);
    forAll(ortho, f)
    {
        // Avoid activating a whole neighbourhood for round-off near the cutoff.
        const scalar cosineTolerance = 1e-7;
        if (ortho[f] >= thresholdCos - cosineTolerance) continue;
        seed[mesh.faceOwner()[f]] = true;
        if (f < mesh.nInternalFaces()) seed[mesh.faceNeighbour()[f]] = true;
    }

    scalarField w(mesh.nPoints(), 0);
    const auto& cellPoints = mesh.cellPoints();
    forAll(seed, c)
    {
        if (!seed[c]) continue;
        forAll(cellPoints[c], i) w[cellPoints[c][i]] = 1;
    }
    syncTools::syncPointList(mesh, w, maxEqOp<scalar>(), scalar(0));
    // Read the previous layer only, independent of edge traversal order.
    const edgeList& edges = mesh.edges();
    for (label layer = 0; layer < layers; ++layer)
    {
        scalarField next(w);
        forAll(edges, i)
        {
            const edge& e = edges[i];
            next[e[0]] = max(next[e[0]], decay*w[e[1]]);
            next[e[1]] = max(next[e[1]], decay*w[e[0]]);
        }
        syncTools::syncPointList(mesh, next, maxEqOp<scalar>(), scalar(0));
        w.transfer(next);
    }
    return w;
}

scalar minFaceTetQualitySimple(const fvMesh& mesh)
{
    const pointField& pts = mesh.points();
    const faceList& faces = mesh.faces();
    const vectorField& cellCentres = mesh.cellCentres();
    const vectorField& faceCentres = mesh.faceCentres();
    const labelUList& owner = mesh.faceOwner();
    const labelUList& neighbour = mesh.faceNeighbour();

    scalar localMinQuality = GREAT;

    forAll(faces, faceI)
    {
        const face& f = faces[faceI];
        if (f.size() < 3)
        {
            continue;
        }

        const point& fC = faceCentres[faceI];

        forAll(f, fp)
        {
            const point& p0 = pts[f[fp]];
            const point& p1 = pts[f[(fp + 1) % f.size()]];
            const scalar edgeLen = mag(p1 - p0);

            if (edgeLen <= VSMALL)
            {
                localMinQuality = 0.0;
                continue;
            }

            const vector triNormal = 0.5 * ((p0 - fC) ^ (p1 - fC));
            const scalar triArea = mag(triNormal);

            if (triArea <= VSMALL)
            {
                localMinQuality = 0.0;
                continue;
            }

            const label ownI = owner[faceI];
            // Face orientation is outward for the owner and inward for the neighbour.
            const scalar ownHeight =
                (fC - cellCentres[ownI]) & (triNormal / triArea);
            const scalar ownVol = triArea * ownHeight / 3.0;
            const scalar ownScale = max(pow(edgeLen, 3), VSMALL);
            localMinQuality = min(localMinQuality, ownVol / ownScale);

            if (faceI < mesh.nInternalFaces())
            {
                const label neiI = neighbour[faceI];
                const scalar neiHeight =
                (cellCentres[neiI] - fC) & (triNormal / triArea);
                const scalar neiVol = triArea * neiHeight / 3.0;
                const scalar neiScale = max(pow(edgeLen, 3), VSMALL);
                localMinQuality = min(localMinQuality, neiVol / neiScale);
            }
        }
    }

    reduce(localMinQuality, minOp<scalar>());
    return localMinQuality;
}


struct InterpolationSource
{
    point pCoords;    // Coordinates of the source point (x, y, z)
    scalar dz;        // Z-deformation value
    scalar dx;        // X-deformation value
    scalar dy;        // Y-deformation value
    scalar area;      // Associated area (e.g., face area for top patches)
    bool isTopCentre; // Flag to distinguish z=0 points from top face centers

    // Default constructor
    InterpolationSource()
    : pCoords(point::zero), dz(0.0), dx(0.0), dy(0.0), area(0.0),
      isTopCentre(false)
    {
    }

    // Serialization for Pstream communication
    void write(Foam::Ostream& os) const
    {
        os << pCoords << " " << dz << " " << dx << " " << dy << " " << area
           << " " << isTopCentre;
    }

    // Deserialization for Pstream communication
    void read(Foam::Istream& is)
    {
        is >> pCoords >> dz >> dx >> dy >> area >> isTopCentre;
    }
};

// Comparison operators used by Pstream.
inline bool operator==(const InterpolationSource& a,
                       const InterpolationSource& b)
{
    return (a.pCoords == b.pCoords && a.dz == b.dz && a.dx == b.dx
            && a.dy == b.dy && a.area == b.area
            && a.isTopCentre == b.isTopCentre);
}

inline bool operator!=(const InterpolationSource& a,
                       const InterpolationSource& b)
{
    return !(a == b);
}

// Overload of stream operators for easy serialization/deserialization
Foam::Ostream& operator<<(Foam::Ostream& os, const InterpolationSource& s)
{
    s.write(os);
    return os;
}

Foam::Istream& operator>>(Foam::Istream& is, InterpolationSource& s)
{
    s.read(is);
    return is;
}


void generateCroppedDEM(const RectangularMatrix<double>& elevation,
                        scalar xllcorner,
                        scalar yllcorner,
                        scalar cellsize,
                        scalar xVent,
                        scalar yVent, // Translation factors
                        scalar xmin,
                        scalar xmax,
                        scalar ymin,
                        scalar ymax,
                        const Foam::fileName& outputFileName)
{
    // Adjust the domain bounds to match the DEM coordinate system
    xmin += xVent;
    xmax += xVent;
    ymin += yVent;
    ymax += yVent;

    // Compute the new cell size ensuring an integer number of rows/cols
    int ncols_new = round((xmax - xmin) / cellsize);
    int nrows_new = round((ymax - ymin) / cellsize);
    scalar cellsize_new = (xmax - xmin) / ncols_new; // Ensure exact fit

    // Compute the new lower-left corner (adjusting for cell center convention)
    scalar xllcorner_new = xmin + 0.5 * cellsize_new;
    scalar yllcorner_new = ymin + 0.5 * cellsize_new;

    Info << "Generating cropped DEM with cellsize: " << cellsize_new << " ("
         << ncols_new << " x " << nrows_new << " grid)" << endl;

    // Open output file
    std::ofstream file(outputFileName);
    if (!file)
    {
        FatalErrorInFunction << "Cannot open output file " << outputFileName
                             << exit(FatalError);
    }

    // Write ASCII Raster Header
    file << "ncols " << ncols_new << "\n";
    file << "nrows " << nrows_new << "\n";
    file << "xllcorner " << xllcorner_new << "\n";
    file << "yllcorner " << yllcorner_new << "\n";
    file << "cellsize " << cellsize_new << "\n";
    file << "NODATA_value -9999\n";

    // Bilinear interpolation over the new grid
    for (int row = 0; row < nrows_new; ++row)
    {
        for (int col = 0; col < ncols_new; ++col)
        {
            // Compute world coordinates of the new cell center
            scalar x = xllcorner_new + (col + 0.5) * cellsize_new;
            scalar y = yllcorner_new
                     + (nrows_new - row - 0.5) * cellsize_new; // Top to bottom

            // Compute corresponding indices in the original DEM
            int i = (y - (yllcorner + 0.5 * cellsize)) / cellsize;
            int j = (x - (xllcorner + 0.5 * cellsize)) / cellsize;

            if (i >= 0 && i < elevation.m() - 1 && j >= 0
                && j < elevation.n() - 1)
            {
                // Compute interpolation weights
                scalar xLerp = (x - (xllcorner + j * cellsize + 0.5 * cellsize))
                             / cellsize;
                scalar yLerp = (y - (yllcorner + i * cellsize + 0.5 * cellsize))
                             / cellsize;

                // Get the four surrounding elevation values
                scalar v00 = elevation(i, j);
                scalar v01 = elevation(i, j + 1);
                scalar v10 = elevation(i + 1, j);
                scalar v11 = elevation(i + 1, j + 1);

                // Bilinear interpolation
                scalar zInterp =
                    v00 * (1 - xLerp) * (1 - yLerp) + v01 * xLerp * (1 - yLerp)
                    + v10 * (1 - xLerp) * yLerp + v11 * xLerp * yLerp;

                file << zInterp << " ";
            }
            else
            {
                file << "-9999 ";
            }
        }
        file << "\n";
    }

    file.close();
    Info << "Cropped DEM saved as " << outputFileName << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Function to compute the normal vector of a triangle formed by points
// p1, p2, p3
vector computeNormal(const point& p1, const point& p2, const point& p3)
{
    vector v1 = p2 - p1; // Edge vector 1
    vector v2 = p3 - p1; // Edge vector 2

    // Compute the cross product of v1 and v2 to get the normal
    vector normal =
        Foam::vector(v1.y() * v2.z() - v1.z() * v2.y(), // x-component
                     v1.z() * v2.x() - v1.x() * v2.z(), // y-component
                     v1.x() * v2.y() - v1.y() * v2.x()  // z-component
        );

    // Normalize the normal vector
    scalar magnitude = mag(normal);
    if (magnitude > SMALL)
    {
        normal /= magnitude;
    }

    return normal;
}

// Function to write a single triangle in binary format
void writeBinaryTriangle(std::ofstream& stlFile,
                         const vector& normal,
                         const point& p1,
                         const point& p2,
                         const point& p3)
{
    // Write normal vector (12 bytes: 3 floats)
    float nx(normal.x());
    float ny(normal.y());
    float nz(normal.z());
    stlFile.write(reinterpret_cast<const char*>(&nx), 4);
    stlFile.write(reinterpret_cast<const char*>(&ny), 4);
    stlFile.write(reinterpret_cast<const char*>(&nz), 4);

    // Write vertex 1 (12 bytes: 3 floats)
    float P1x(p1.x());
    float P1y(p1.y());
    float P1z(p1.z());
    stlFile.write(reinterpret_cast<const char*>(&P1x), 4);
    stlFile.write(reinterpret_cast<const char*>(&P1y), 4);
    stlFile.write(reinterpret_cast<const char*>(&P1z), 4);

    // Write vertex 2 (12 bytes: 3 floats)
    float P2x(p2.x());
    float P2y(p2.y());
    float P2z(p2.z());
    stlFile.write(reinterpret_cast<const char*>(&P2x), 4);
    stlFile.write(reinterpret_cast<const char*>(&P2y), 4);
    stlFile.write(reinterpret_cast<const char*>(&P2z), 4);

    // Write vertex 3 (12 bytes: 3 floats)
    float P3x(p3.x());
    float P3y(p3.y());
    float P3z(p3.z());
    stlFile.write(reinterpret_cast<const char*>(&P3x), 4);
    stlFile.write(reinterpret_cast<const char*>(&P3y), 4);
    stlFile.write(reinterpret_cast<const char*>(&P3z), 4);

    // Write attribute byte count (2 bytes, set to 0)
    char attribute[2] = "0";
    stlFile.write(attribute, 2);
}

// Function to write STL surface in binary format
void writeBinarySTL(const word& stlFileName,
                    const RectangularMatrix<scalar>& elevation,
                    scalar xOffset,
                    scalar yOffset,
                    scalar cellSize)
{
    std::ofstream stlFile(stlFileName.c_str(), std::ios::binary);
    if (!stlFile)
    {
        FatalErrorInFunction << "Cannot open STL file " << stlFileName
                             << " for writing" << exit(FatalError);
    }

    // Write 80-byte header (just fill with 0 or any message)
    char header[80] = "Generated by OpenFOAM";
    stlFile.write(header, sizeof(header));

    // Get dimensions of the elevation grid
    const label numRows = elevation.m();
    const label numCols = elevation.n();

    // Write triangle count (4 bytes)
    auto triangleCount =
        static_cast<uint32_t>(2 * (numRows - 1) * (numCols - 1));
    stlFile.write(reinterpret_cast<const char*>(&triangleCount),
                  sizeof(triangleCount));

    // Loop over each cell in the grid and create two triangles per cell
    for (label i = 0; i < numRows - 1; ++i)
    {
        for (label j = 0; j < numCols - 1; ++j)
        {
            // Get corner points of the cell

            // Top-left corner
            point p1(xOffset + j * cellSize,
                     yOffset + i * cellSize,
                     elevation(i, j));

            // Top-right corner
            point p2(xOffset + (j + 1) * cellSize,
                     yOffset + i * cellSize,
                     elevation(i, j + 1));

            // Bottom-left corner
            point p3(xOffset + j * cellSize,
                     yOffset + (i + 1) * cellSize,
                     elevation(i + 1, j));

            // Bottom-right corner
            point p4(xOffset + (j + 1) * cellSize,
                     yOffset + (i + 1) * cellSize,
                     elevation(i + 1, j + 1));

            // First triangle (p1, p2, p3)
            vector normal1 = computeNormal(p1, p2, p3);

            writeBinaryTriangle(stlFile, normal1, p1, p2, p3);

            // Second triangle (p2, p4, p3)
            vector normal2 = computeNormal(p2, p4, p3);
            writeBinaryTriangle(stlFile, normal2, p2, p4, p3);
        }
    }

    stlFile.close();
    Info << "Binary STL surface written to " << stlFileName << endl;
}

// Function to write STL surface from the elevation grid
void writeSTL(const word& stlFileName,
              const RectangularMatrix<scalar>& elevation,
              scalar xOffset,
              scalar yOffset,
              scalar cellSize)
{
    std::ofstream stlFile(stlFileName.c_str());
    if (!stlFile)
    {
        FatalErrorInFunction << "Cannot open STL file " << stlFileName
                             << " for writing" << exit(FatalError);
    }

    // Write STL file header
    stlFile << "solid topoSurface" << "\n";

    // Get dimensions of the elevation grid
    const label numRows = elevation.m();
    const label numCols = elevation.n();

    // Loop over each cell in the grid and create two triangles per cell
    for (label i = 0; i < numRows - 1; ++i)
    {
        for (label j = 0; j < numCols - 1; ++j)
        {
            // Get corner points of the cell (elevation grid)

            // Top-left corner
            vector p1(xOffset + j * cellSize,
                      yOffset + i * cellSize,
                      elevation(i, j));

            // Top-right corner
            vector p2(xOffset + (j + 1) * cellSize,
                      yOffset + i * cellSize,
                      elevation(i, j + 1));

            // Bottom-left corner
            vector p3(xOffset + j * cellSize,
                      yOffset + (i + 1) * cellSize,
                      elevation(i + 1, j));

            // Bottom-right corner
            vector p4(xOffset + (j + 1) * cellSize,
                      yOffset + (i + 1) * cellSize,
                      elevation(i + 1, j + 1));
            // First triangle (p1, p2, p3) - Top-left, top-right, bottom-left
            vector normal1 = computeNormal(p1, p2, p3);
            stlFile << "  facet normal " << normal1.x() << " " << normal1.y()
                    << " " << normal1.z() << "\n";
            stlFile << "    outer loop" << "\n";
            stlFile << "      vertex " << p1.x() << " " << p1.y() << " "
                    << p1.z() << "\n";
            stlFile << "      vertex " << p2.x() << " " << p2.y() << " "
                    << p2.z() << "\n";
            stlFile << "      vertex " << p3.x() << " " << p3.y() << " "
                    << p3.z() << "\n";
            stlFile << "    endloop" << "\n";
            stlFile << "  endfacet" << "\n";

            // Second triangle (p2, p4, p3) - Top-right, bottom-right,
            // bottom-left
            vector normal2 = computeNormal(p2, p4, p3);
            stlFile << "  facet normal " << normal2.x() << " " << normal2.y()
                    << " " << normal2.z() << "\n";
            stlFile << "    outer loop" << "\n";
            stlFile << "      vertex " << p2.x() << " " << p2.y() << " "
                    << p2.z() << "\n";
            stlFile << "      vertex " << p4.x() << " " << p4.y() << " "
                    << p4.z() << "\n";
            stlFile << "      vertex " << p3.x() << " " << p3.y() << " "
                    << p3.z() << "\n";
            stlFile << "    endloop" << "\n";
            stlFile << "  endfacet" << "\n";
        }
    }

    // Write STL file footer
    stlFile << "endsolid topoSurface" << "\n";

    stlFile.close();
    Info << "STL surface written to " << stlFileName << endl;
}

scalar minQuality(const polyMesh& mesh,
                  const point& cC,
                  const label fI,
                  const bool isOwner,
                  const label faceBasePtI)
{
    // Does fan decomposition of face (starting at faceBasePti) and determines
    // min quality over all resulting tets.

    const pointField& pPts = mesh.points();
    const face& f = mesh.faces()[fI];
    const point& tetBasePt = pPts[f[faceBasePtI]];

    scalar thisBaseMinTetQuality = vGreat;

    for (label tetPtI = 1; tetPtI < f.size() - 1; tetPtI++)
    {
        label facePtI = (tetPtI + faceBasePtI) % f.size();
        label otherFacePtI = f.fcIndex(facePtI);

        label ptAI = -1;
        label ptBI = -1;

        if (isOwner)
        {
            ptAI = f[facePtI];
            ptBI = f[otherFacePtI];
        }
        else
        {
            ptAI = f[otherFacePtI];
            ptBI = f[facePtI];
        }

        const point& pA = pPts[ptAI];
        const point& pB = pPts[ptBI];

        tetPointRef tet(cC, tetBasePt, pA, pB);

        scalar tetQuality = tet.quality();

        if (tetQuality < thisBaseMinTetQuality)
        {
            thisBaseMinTetQuality = tetQuality;
        }
    }
    return thisBaseMinTetQuality;
}

// Function to compute the face flatness
scalar calculateFlatness(const face& f, const pointField& points)
{
    // Compute an estimate of the centre as the average of the points
    point pAvg = Zero;
    forAll(f, fp)
    {
        pAvg += points[f[fp]];
    }
    pAvg /= f.size();

    // Compute the face area normal and unit normal
    vector sumA = Zero;
    forAll(f, fp)
    {
        const point& p = points[f[fp]];
        const point& pNext = points[f.nextLabel(fp)];

        const vector a = (pNext - p) ^ (pAvg - p);
        sumA += a;
    }
    const vector sumAHat = normalised(sumA);

    // Compute the area-weighted sum of the triangle centres
    scalar sumAn = 0;
    vector sumAnc = Zero;
    forAll(f, fp)
    {
        const point& p = points[f[fp]];
        const point& pNext = points[f.nextLabel(fp)];

        const vector a = (pNext - p) ^ (pAvg - p);
        const vector c = p + pNext + pAvg;

        const scalar an = a & sumAHat;

        sumAn += an;
        sumAnc += an * c;
    }
    point fc = (1.0 / 3.0) * sumAnc / sumAn;

    // Calculate the sum of the magnitude of areas and compare to magnitude
    // of sum of areas
    scalar summA = 0.0;
    vector sumN = Zero;

    forAll(f, fp)
    {
        const point& thisPoint = points[f[fp]];
        const point& nextPoint = points[f.nextLabel(fp)];

        // Triangle around fc
        const vector n = 0.5 * ((nextPoint - thisPoint) ^ (fc - thisPoint));

        summA += mag(n);
        sumN += n;
    }

    scalar magArea = mag(sumN);
    scalar faceFlatness = magArea / summA;

    return faceFlatness;
}

// Function to compute the interpolation of dz at any mesh point, based on the
// inverse of the distance
point inverseDistanceInterpolationDz(const scalar& Ldef,
                                     const scalar& alpha,
                                     const scalar& coeffVertDeformation,
                                     const point& internalPoint,
                                     const scalarField& boundaryPointsX,
                                     const scalarField& boundaryPointsY,
                                     const scalarField& boundaryPointsZ,
                                     const scalarField& boundaryDz,
                                     const scalarField& boundaryDx,
                                     const scalarField& boundaryDy,
                                     const scalarField& boundaryAreas,
                                     const scalar& distThr)
{
    // Initialize variables
    point DeltaInterp;
    const label n = boundaryDz.size();

    // Precompute alpha^5
    const scalar alpha5 = alpha * alpha * alpha * alpha * alpha;

    // Variables for interpolation
    scalar NumZ(0.0);
    scalar NumX(0.0);
    scalar NumY(0.0);
    scalar Den(0.0);
    scalar Den_z(0.0);
    scalar distance_z, LbyD_z, LbyD3_z, weight_z;
    scalar distance, LbyD, LbyD3, weight;
    scalar dist2_xy;
    scalar dist2_z;

    for (label i = 0; i < n; ++i)
    {

        dist2_xy = sqr(internalPoint.x() - boundaryPointsX[i])
                 + sqr(internalPoint.y() - boundaryPointsY[i]);

        dist2_z = sqr(internalPoint.z() - boundaryPointsZ[i]);

        distance = Foam::sqrt(dist2_xy + dist2_z);

        distance_z = Foam::sqrt(dist2_xy + coeffVertDeformation * dist2_z);

        if (distance < 1.e-3 * distThr)
        {
            DeltaInterp = vector(boundaryDx[i], boundaryDy[i], boundaryDz[i]);
            return DeltaInterp;
        }

        LbyD = Ldef / distance;
        LbyD3 = LbyD * LbyD * LbyD;
        weight = boundaryAreas[i] * (LbyD3 + alpha5 * LbyD3 * LbyD * LbyD);

        NumX += weight * boundaryDx[i];
        NumY += weight * boundaryDy[i];
        Den += weight;

        if (coeffVertDeformation < 1.0)
        {
            LbyD_z = Ldef / distance_z;
            LbyD3_z = LbyD_z * LbyD_z * LbyD_z;
            weight_z = boundaryAreas[i]
                     * (LbyD3_z + alpha5 * LbyD3_z * LbyD_z * LbyD_z);
        }
        else
        {
            weight_z = weight;
        }

        NumZ += weight_z * boundaryDz[i];
        Den_z += weight_z;
    }

    DeltaInterp = vector(NumX / Den, NumY / Den, NumZ / Den_z);

    return DeltaInterp;
}

// Function to compute the interpolation of dz at z=0 points, based on the
// inverse of the distance
Tuple2<scalar, scalar>
inverseDistanceInterpolationDzBottom(const point& internalPoint,
                                     const scalarField& boundaryPointsX,
                                     const scalarField& boundaryPointsY,
                                     const scalarField& boundaryVal1,
                                     const scalarField& boundaryVal2,
                                     const scalar& interpRelRadius,
                                     const scalar& distThr)
{
    scalar interpolatedVal1(0.0);
    scalar interpolatedVal2(0.0);

    const label n = boundaryVal1.size();
    scalar minValue = GREAT;
    label minIndex = -1;
    const scalar eps = 1e-2;

    // Calculate distances and find the minimum in a single loop
    scalarField distances(n);
    for (label i = 0; i < n; ++i)
    {
        distances[i] =
            Foam::sqrt(Foam::sqr(internalPoint.x() - boundaryPointsX[i])
                       + Foam::sqr(internalPoint.y() - boundaryPointsY[i]));

        if (distances[i] < minValue)
        {
            minValue = distances[i];
            minIndex = i;
        }
    }

    // Special case: very close to a boundary point
    if (minValue < 1.e-3 * distThr)
    {
        interpolatedVal1 = boundaryVal1[minIndex];
        interpolatedVal2 = boundaryVal2[minIndex];
    }
    else
    {
        // General case: weighted interpolation
        scalar NumVal2(0.0), NumVal1(0.0), Den(0.0);

        const scalar radiusThreshold = interpRelRadius * minValue;

        for (label i = 0; i < n; ++i)
        {
            scalar distance = distances[i];
            scalar weight = 0.0;

            // Neglect points outside the relative radius
            if ((distance / radiusThreshold - 1.0) < eps)
            {
                weight = minValue / (distance * distance);
            }

            NumVal1 += weight * boundaryVal1[i];
            NumVal2 += weight * boundaryVal2[i];
            Den += weight;
        }
        interpolatedVal1 = NumVal1 / Den;
        interpolatedVal2 = NumVal2 / Den;
    }

    return Tuple2<scalar, scalar>(interpolatedVal1, interpolatedVal2);
}

// Function to calculate the average of a sub-block
double calculateBlockAverage(const RectangularMatrix<double>& elevation,
                             label startRow,
                             label startCol,
                             label blockSize,
                             label maxRows,
                             label maxCols)
{
    double sum = 0.0;
    label count = 0;

    for (label i = startRow; i < startRow + blockSize && i < maxRows; ++i)
    {
        for (label j = startCol; j < startCol + blockSize && j < maxCols; ++j)
        {
            sum += elevation(i, j);
            ++count;
        }
    }
    return sum / count;
}

// Function to subsample a 2D array (used to sub-sample the
// elevation data and save the STL file)
RectangularMatrix<double>
subsampleMatrix(const RectangularMatrix<double>& elevation,
                int ncols,
                int nrows,
                label blockSize)
{
    // New dimensions
    label newRows = nrows / blockSize;
    label newCols = ncols / blockSize;

    // Create a new matrix for the subsampled data
    RectangularMatrix<double> subsampled(newRows, newCols, 0.0);

    // Fill the subsampled matrix
    for (label i = 0; i < newRows; ++i)
    {
        for (label j = 0; j < newCols; ++j)
        {
            subsampled(i, j) = calculateBlockAverage(elevation,
                                                     i * blockSize,
                                                     j * blockSize,
                                                     blockSize,
                                                     nrows,
                                                     ncols);
        }
    }
    return subsampled;
}

Tuple2<scalar, scalar> interpolateNegDeformation(scalar z,
                                                 const bool useNegDeformation,
                                                 const scalarList& zNeg,
                                                 const scalarList& dxNeg,
                                                 const scalarList& dyNeg)
{
    if (!useNegDeformation) return Tuple2<scalar, scalar>(0.0, 0.0);

    if (z >= 0.0)
        return Tuple2<scalar, scalar>(0.0,
                                      0.0); // Above or at z=0 → No deformation

    if (z > zNeg[0]) // Interpolate between (0,0) at z=0 and (dxNeg[0],
                     // dyNeg[0]) at zNeg[0]
    {
        scalar w = z / zNeg[0]; // Weight factor (z=0 → w=0, z=zNeg[0] → w=1)
        scalar interpDx = w * dxNeg[0];
        scalar interpDy = w * dyNeg[0];
        return Tuple2<scalar, scalar>(interpDx, interpDy);
    }

    if (z <= zNeg.last()) // Below lowest zNeg → Constant deformation
    {
        return Tuple2<scalar, scalar>(dxNeg.last(), dyNeg.last());
    }

    // Find the two closest points for linear interpolation
    for (label i = 0; i < zNeg.size() - 1; ++i)
    {
        if (zNeg[i] >= z && z > zNeg[i + 1])
        {
            scalar w = (z - zNeg[i + 1])
                     / (zNeg[i] - zNeg[i + 1]); // Interpolation weight
            scalar interpDx = w * dxNeg[i] + (1 - w) * dxNeg[i + 1];
            scalar interpDy = w * dyNeg[i] + (1 - w) * dyNeg[i + 1];
            return Tuple2<scalar, scalar>(interpDx, interpDy);
        }
    }

    return Tuple2<scalar, scalar>(0.0, 0.0); // Should never reach this point
}

//--------------------------------------------------------------

// Keep the deformed geometry as the reference for all trials and repairs.
static void smoothMesh(fvMesh& mesh, const SmoothingControls& controls)
{
    const label nSmoothIter = controls.maxIterations;
    const scalar maxRotationAngleDeg = controls.rotationAngle;
    const scalar qualityThresholdDeg = controls.maxNonOrthogonality;
    const scalar activeDeg = controls.rotationThreshold;
    const scalar rmsDeg = max(0.0, qualityThresholdDeg - 15);
    const scalar weightDeg = min(activeDeg, rmsDeg);
    const scalar qualityCosThreshold = Foam::cos(degToRad(qualityThresholdDeg));
    const scalar activeCos = Foam::cos(degToRad(activeDeg));
    const scalar rmsCos = Foam::cos(degToRad(rmsDeg));
    const scalar skewTarget = controls.maxSkewness;
    const scalar skewRelax = controls.skewnessRelaxation;
    const label laplacianFrequency = controls.laplacianFrequency;
    const scalar laplacianRelaxFactor = controls.laplacianRelaxation;
    const label normalAwareLayers = controls.protectedLayers;
    const bool continuous = controls.sizeLimiter != "local";
    const bool hybrid = controls.sizeLimiter == "hybrid";
    const scalar minLength = 1 - controls.edgeVariation;
    const scalar maxLength = 1 + controls.edgeVariation;
    const scalar minVolume = 1 - controls.volumeVariation;
    const scalar maxVolume = 1 + controls.volumeVariation;

    // Internal safeguards shared by all cases.
    const scalar normalAwareNormalRelax = 0.1;
    const scalar minAllowedTetQuality = 1e-15;
    const scalar laplacianBacktrackingFactor = 0.5;
    const scalar laplacianMinRelaxFactor = 0.003;
    const scalar concavityTolerance = SMALL;
    const scalar skewWeight = 4;
    const label layers = 3;
    const scalar decay = 0.65;
    const scalar drift = 0.25;

    Info << "Smoothing: up to " << nSmoothIter << " iterations, limiter "
         << controls.sizeLimiter << ", protected layers " << normalAwareLayers
         << ", target skewness " << skewTarget << endl;
    Info << "Thresholds (deg): stop " << qualityThresholdDeg
         << ", rotation " << activeDeg << ", weight " << weightDeg
         << ", RMS " << rmsDeg << endl;

    // Keep terrain fixed. Build an orthonormal basis of the constrained
    // directions at each other point, including shared edges and wedge axes.
    const auto isTerrain = [](const polyPatch& pp)
    {
        return pp.name() == "terrain" || pp.inGroup("terrain");
    };
    boolList fixedPoint(mesh.nPoints(), false);
    vectorField firstNormal(mesh.nPoints(), vector::zero);
    vectorField secondNormal(mesh.nPoints(), vector::zero);
    forAll(mesh.boundary(), patchI)
    {
        const polyPatch& pp = mesh.poly().boundary()[patchI];
        if (isA<processorPolyPatch>(pp)) continue;
        if (isTerrain(pp))
        {
            for (const label p : pp.meshPoints()) fixedPoint[p] = true;
            continue;
        }

        // Accumulate separately per physical patch so a corner is never
        // replaced by a single averaged normal. Include remote faces.
        vectorField normals(mesh.nPoints(), vector::zero);
        forAll(pp, i)
        {
            const label f = pp.start() + i;
            for (const label p : mesh.faces()[f])
                normals[p] += mesh.faceAreas()[f];
        }
        syncTools::syncPointList(mesh, normals, plusEqOp<vector>(), vector::zero);
        forAll(normals, p)
        {
            if (mag(normals[p]) <= VSMALL) continue;
            vector n = normalised(normals[p]);
            vector& a = firstNormal[p];
            vector& b = secondNormal[p];
            n -= (n & a)*a;
            n -= (n & b)*b;
            if (mag(n) < 1e-8) continue;
            if (magSqr(a) == 0) a = normalised(n);
            else if (magSqr(b) == 0) b = normalised(n);
            else fixedPoint[p] = true;
        }
    }
    syncTools::syncPointList(mesh, fixedPoint, orEqOp<bool>(), false);

    // Attenuate normal motion near terrain patches in both smoothing steps.
    boolList normalAwarePoint(mesh.nPoints(), false);
    vectorField normalAwareNormal(mesh.nPoints(), vector::zero);

    if (normalAwareLayers > 0)
    {
        Info << "Building normal-aware smoothing mask from terrain patches..."
             << endl;

        boolList frontier(mesh.nPoints(), false);

        const faceList& faces = mesh.faces();
        const vectorField& faceAreas = mesh.faceAreas();

        forAll(mesh.boundary(), patchI)
        {
            const polyPatch& pp = mesh.poly().boundary()[patchI];

            if (!isA<processorPolyPatch>(pp) && isTerrain(pp))
            {
                Info << "  - Using patch '" << pp.name()
                     << "' for terrain-normal smoothing." << endl;

                forAll(pp, i)
                {
                    const label faceI = pp.start() + i;
                    vector n = faceAreas[faceI];

                    if (mag(n) > VSMALL)
                    {
                        n /= mag(n);

                        const face& f = faces[faceI];
                        forAll(f, fp)
                        {
                            const label pI = f[fp];
                            frontier[pI] = true;
                            normalAwareNormal[pI] += n;
                        }
                    }
                }
            }
        }

        syncTools::syncPointList(mesh, frontier, orEqOp<bool>(), false);
        syncTools::syncPointList(
            mesh, normalAwareNormal, plusEqOp<vector>(), vector::zero);

        forAll(normalAwareNormal, pI)
        {
            if (mag(normalAwareNormal[pI]) > VSMALL)
            {
                normalAwareNormal[pI] /= mag(normalAwareNormal[pI]);
            }
        }

        const edgeList& edges = mesh.edges();

        // A shared edge must contribute once across all processor copies.
        labelList multiplicity(edges.size(), 1);
        syncTools::syncEdgeList(mesh, multiplicity, plusEqOp<label>(), 0);

        for (label layer = 0; layer < normalAwareLayers; ++layer)
        {
            boolList nextFrontier(mesh.nPoints(), false);
            vectorField nextNormal(mesh.nPoints(), vector::zero);

            forAll(edges, edgeI)
            {
                const edge& e = edges[edgeI];
                const label p0 = e[0];
                const label p1 = e[1];

                if (frontier[p0] && !fixedPoint[p1])
                {
                    normalAwarePoint[p1] = true;
                    nextFrontier[p1] = true;
                    nextNormal[p1] += normalAwareNormal[p0]
                        /scalar(multiplicity[edgeI]);
                }

                if (frontier[p1] && !fixedPoint[p0])
                {
                    normalAwarePoint[p0] = true;
                    nextFrontier[p0] = true;
                    nextNormal[p0] += normalAwareNormal[p1]
                        /scalar(multiplicity[edgeI]);
                }
            }

            syncTools::syncPointList(
                mesh, normalAwarePoint, orEqOp<bool>(), false);
            syncTools::syncPointList(
                mesh, nextFrontier, orEqOp<bool>(), false);
            syncTools::syncPointList(
                mesh, nextNormal, plusEqOp<vector>(), vector::zero);

            forAll(nextNormal, pI)
            {
                if (mag(nextNormal[pI]) > VSMALL)
                {
                    nextNormal[pI] /= mag(nextNormal[pI]);
                    normalAwareNormal[pI] = nextNormal[pI];
                }
            }

            frontier = nextFrontier;
        }

        label nProtected = 0;
        forAll(normalAwarePoint, pI)
        {
            if (normalAwarePoint[pI])
            {
                ++nProtected;
            }
        }
        reduce(nProtected, sumOp<label>());

        Info << "  - Normal-aware points: " << nProtected << endl;
    }

    // Project last so near-terrain damping cannot reintroduce
    // a normal displacement in either sign of the trial step.
    const auto constrain = [&](const label p, vector& d)
    {
        if (fixedPoint[p])
        {
            d = vector::zero;
            return;
        }
        if (normalAwarePoint[p])
        {
            const vector& n = normalAwareNormal[p];
            d -= normalAwareNormalRelax*(d & n)*n;
        }
        d -= (d & firstNormal[p])*firstNormal[p];
        d -= (d & secondNormal[p])*secondNormal[p];
    };

    scalarField skew;
    const auto master = syncTools::getMasterFaces(mesh);
    scalarField ortho(mesh.nFaces());
    struct Quality
    {
        scalar angle, rms, score, minTet, maxSkew;
        label concave, above;
    };
    // Reference geometry after terrain deformation, before any smoothing.
    scalarField refVolumes, refLengths;
    {
        mesh.clearGeom();
        refVolumes = mesh.cellVolumes();
        refLengths.setSize(mesh.nEdges());
        const edgeList& edges = mesh.edges();
        forAll(edges, e)
        {
            const edge& ab = edges[e];
            refLengths[e] = mag(mesh.points()[ab[0]] - mesh.points()[ab[1]]);
        }
        if (gMin(refVolumes) <= VSMALL || gMin(refLengths) <= VSMALL)
        {
            FatalErrorInFunction << "Invalid deformed reference geometry"
                << exit(FatalError);
        }
        Info << "Local size bounds: edge " << minLength << " to " << maxLength
             << ", volume " << minVolume << " to " << maxVolume << endl;
    }

    label limitedTrials = 0, sizeRejections = 0;
    label fractionalTrials = 0;
    label fallbackTrials = 0, fallbackAccepted = 0;
    bool usedFallback = false;
    // Anchor each trial at the last accepted mesh. Ratios always refer
    // to the initial deformed mesh, including after backtracking.
    scalarField beforeVolumes;
    const auto limitSizes = [&](const pointField& before)
    {
        const edgeList& edges = mesh.edges();
        pointField& pts = const_cast<pointField&>(mesh.points());
        scalarField factor(mesh.nPoints(), 1);
        usedFallback = false;
        const label fractionalPasses = continuous ? 6 : 0;
        const label maxPass = fractionalPasses + ((!continuous || hybrid) ? 4 : 0);
        bool fractional = false;
        for (label pass = 0; pass <= maxPass; ++pass)
        {
            // Once fractional passes are exhausted, alpha stays zero
            // only on vertices of the remaining violating elements.
            const bool scaleMotion = pass < fractionalPasses;
            bool bad = false;
            forAll(edges, e)
            {
                const edge& ab = edges[e];
                const vector end = pts[ab[0]] - pts[ab[1]];
                const scalar len = mag(end);
                const scalar lo = minLength*refLengths[e];
                const scalar hi = maxLength*refLengths[e];
                if (len >= lo && len <= hi) continue;
                bad = true;
                scalar alpha = 0;
                if (scaleMotion)
                {
                    // Bracket the crossing of the violated length bound.
                    const vector start = before[ab[0]] - before[ab[1]];
                    scalar left = 0, right = 1;
                    for (label k = 0; k < 32; ++k)
                    {
                        const scalar mid = 0.5*(left + right);
                        const scalar l = mag(start + mid*(end - start));
                        if (l >= lo && l <= hi) left = mid;
                        else right = mid;
                    }
                    alpha = 0.98*left;
                }
                factor[ab[0]] = min(factor[ab[0]], alpha);
                factor[ab[1]] = min(factor[ab[1]], alpha);
            }
            const scalarField& volumes = mesh.cellVolumes();
            forAll(volumes, c)
            {
                const scalar lo = minVolume*refVolumes[c];
                const scalar hi = maxVolume*refVolumes[c];
                const scalar v = volumes[c];
                if (v >= lo && v <= hi) continue;
                bad = true;
                scalar alpha = 0;
                if (scaleMotion && mag(v - beforeVolumes[c]) > VSMALL)
                {
                    // Secant estimate only. Recompute the actual volumes
                    // after applying the most restrictive incident factor.
                    const scalar bound = v < lo ? lo : hi;
                    alpha = 0.98*max(0.0, min(1.0,
                        (bound - beforeVolumes[c])/(v - beforeVolumes[c])));
                }
                const labelList& vertices = mesh.cellPoints()[c];
                forAll(vertices, i)
                {
                    const label p = vertices[i];
                    factor[p] = min(factor[p], alpha);
                }
            }
            reduce(bad, orOp<bool>());
            if (!bad)
            {
                if (continuous && pass)
                {
                    reduce(fractional, orOp<bool>());
                    if (fractional) ++fractionalTrials;
                }
                return true;
            }
            if (!pass) ++limitedTrials;
            if (pass == maxPass) break;
            if (hybrid && pass == fractionalPasses)
            {
                usedFallback = true;
                ++fallbackTrials;
            }
            syncTools::syncPointList(mesh, factor, minEqOp<scalar>(), scalar(1));
            forAll(factor, p)
            {
                if (factor[p] >= 1) continue;
                if (factor[p] > 0)
                {
                    const vector motion = pts[p] - before[p];
                    if (magSqr(motion) > VSMALL) fractional = true;
                    pts[p] = before[p] + factor[p]*motion;
                }
                else pts[p] = before[p];
            }
            factor = scalar(1);
            mesh.clearGeom();
        }
        ++sizeRejections;
        return false;
    };

    const auto measure = [&]()
    {
        ortho = meshCheck::faceOrthogonality(
            mesh, mesh.faceAreas(), mesh.cellCentres());
        scalar worst = 1, sumSq = 0;
        label n = 0, above = 0;
        forAll(ortho, f)
        {
            if (!master[f]) continue;
            ++n;
            worst = min(worst, ortho[f]);
            if (ortho[f] < qualityCosThreshold) ++above;
            if (ortho[f] < rmsCos)
            {
                const scalar excess = radToDeg(Foam::acos(max(-1.0, ortho[f])))
                                    - rmsDeg;
                sumSq += sqr(excess);
            }
        }
        reduce(worst, minOp<scalar>());
        reduce(sumSq, sumOp<scalar>());
        reduce(n, sumOp<label>());
        reduce(above, sumOp<label>());
        const scalar angle = radToDeg(Foam::acos(max(-1.0, worst)));
        const scalar rms = Foam::sqrt(sumSq/max(n, label(1)));
        Quality q{angle, rms, angle + rms,
                  minFaceTetQualitySimple(mesh), 0, 0, above};
        skew = meshCheck::faceSkewness
        (
            mesh, mesh.points(), mesh.faceCentres(),
            mesh.faceAreas(), mesh.cellCentres()
        );
        q.maxSkew = gMax(skew);
        q.score += skewWeight*max(scalar(0), q.maxSkew - skewTarget);
        q.concave = countConcaveCellsSimple(mesh, concavityTolerance);
        return q;
    };

    // mesh.points() holds the current state between trials.
    mesh.clearGeom();
    Quality current = measure(), best = current;
    pointField bestPoints(mesh.points());
    Info << "Initial worst non-orthogonality: " << best.angle
         << " deg, above target " << best.above << ", RMS excess "
         << best.rms << ", signed tet " << best.minTet << endl;

    scalarField gain(mesh.nPoints(), 1);
    const auto admissible = [&](const Quality& q)
    {
        return !q.concave && q.minTet >= minAllowedTetQuality;
    };
    const auto reached = [&](const Quality& q)
    {
        return admissible(q) && !q.above && q.maxSkew <= skewTarget;
    };
    Info << "Initial max skewness " << current.maxSkew
         << ", target " << skewTarget << ", relaxation " << skewRelax
         << ", weight (deg) " << skewWeight << endl;
    scalar rotation = maxRotationAngleDeg;
    label stalled = 0;
    bool skipRotation = false;
    const label period = laplacianFrequency > 0 ? laplacianFrequency : 20;
    const label maxStalled = 2*period;
    label bestIter = 0;
    word reason("iterationLimit");
    for (label iter = 1; iter <= nSmoothIter && !reached(current); ++iter)
    {
        if (current.angle <= activeDeg && current.maxSkew <= skewTarget
         && !current.concave)
        {
            reason = "noLocalSeeds";
            break;
        }
        const bool lap = laplacianFrequency > 0
            && (iter % period == 0 || skipRotation);
        if (skipRotation && !lap)
        {
            reason = "rotationRejected";
            break;
        }
        vectorField delta(mesh.nPoints(), vector::zero);
        const bool translate = !lap && current.maxSkew > skewTarget;
        vectorField shift(translate ? mesh.nPoints() : 0, vector::zero);
        if (lap)
        {
            delta = getCentroidalTargetPoints(mesh) - mesh.points();
            delta *= laplacianRelaxFactor;
            const scalarField w = localLaplacianWeights
            (
                mesh, ortho, activeCos, concavityTolerance, layers, decay
            );
            forAll(delta, p) delta[p] *= w[p]*gain[p];
        }
        else
        {
            pointField neighbour;
            syncTools::swapBoundaryCellPositions(mesh, mesh.cellCentres(), neighbour);
            scalarField weights(mesh.nPoints(), 0);
            if (translate)
            {
                scalarField sums(mesh.nPoints(), 0);
                const auto& centres = mesh.cellCentres();
                const auto& cellPoints = mesh.cellPoints();
                forAll(skew, f)
                {
                    if (!master[f] || skew[f] <= skewTarget) continue;
                    const label own = mesh.faceOwner()[f];
                    const vector r = mesh.faceCentres()[f] - centres[own];
                    const vector n = normalised(mesh.faceAreas()[f]);
                    const bool internal = f < mesh.nInternalFaces();
                    const bool fixed = !internal
                        && !mesh.poly().boundary()
                            [mesh.poly().boundary().whichPatch(f)].coupled();
                    vector move;
                    if (fixed)
                    {
                        // Move the owner centre towards the wall-normal line.
                        move = r - (r & n)*n;
                    }
                    else
                    {
                        const point& other = internal
                            ? centres[mesh.faceNeighbour()[f]]
                            : neighbour[f - mesh.nInternalFaces()];
                        const vector d = other - centres[own];
                        if (mag(n & d) <= SMALL*mag(d)) continue;
                        move = ((n & r)/(n & d))*d - r;
                    }
                    const scalar w = skew[f] - skewTarget;
                    // Fade the translation smoothly at the skewness target.
                    move *= skewRelax*w/skew[f];
                    const labelUList& pts = fixed
                        ? static_cast<const labelUList&>(cellPoints[own])
                        : static_cast<const labelUList&>(mesh.faces()[f]);
                    forAll(pts, i)
                    {
                        const label p = pts[i];
                        if (fixedPoint[p]) continue;
                        shift[p] += w*move;
                        sums[p] += w;
                    }
                }
                syncTools::syncPointList(mesh, shift, plusEqOp<vector>(), vector::zero);
                syncTools::syncPointList(mesh, sums, plusEqOp<scalar>(), scalar(0));
                forAll(shift, p)
                    if (sums[p] > VSMALL) shift[p] /= sums[p];
            }
            // Each coupled face contributes only once across processors.
            forAll(ortho, f)
            {
                if (!master[f] || ortho[f] >= activeCos) continue;
                const point& other = f < mesh.nInternalFaces()
                    ? mesh.cellCentres()[mesh.faceNeighbour()[f]]
                    : neighbour[f - mesh.nInternalFaces()];
                const vector d = other - mesh.cellCentres()[mesh.faceOwner()[f]];
                const vector axis = normalised(mesh.faceAreas()[f]) ^ normalised(d);
                if (mag(axis) <= SMALL) continue;
                const scalar angle = Foam::acos(max(-1.0, ortho[f]));
                const scalar excess = max(scalar(0), angle - degToRad(activeDeg));
                const scalar weight = max(scalar(0), angle - degToRad(weightDeg));
                const quaternion R(normalised(axis), min(excess, degToRad(rotation)));
                const face& facePts = mesh.faces()[f];
                forAll(facePts, i)
                {
                    const label p = facePts[i];
                    if (fixedPoint[p]) continue;
                    const vector r = mesh.points()[p] - mesh.faceCentres()[f];
                    delta[p] += weight*(R.transform(r) - r);
                    weights[p] += weight;
                }
            }
            syncTools::syncPointList(mesh, delta, plusEqOp<vector>(), vector::zero);
            syncTools::syncPointList(mesh, weights, plusEqOp<scalar>(), scalar(0));
            forAll(delta, p)
                if (weights[p] > VSMALL) delta[p] /= weights[p];
        }

        forAll(delta, p)
        {
            constrain(p, delta[p]);
            if (translate) constrain(p, shift[p]);
        }
        const pointField before(mesh.points());
        if (continuous) beforeVolumes = mesh.cellVolumes();
        const scalarField beforeOrtho(ortho);
        const scalarField beforeSkew(skew);
        scalar scale = 1;
        bool accepted = false;
        for (label trial = 0; trial < 12; ++trial)
        {
            const_cast<pointField&>(mesh.points()) = before + scale*delta;
            // Only reverse the rotational contribution in opposite trials.
            if (translate)
                const_cast<pointField&>(mesh.points()) += mag(scale)*shift;
            mesh.clearGeom();
            const bool sizeOK = limitSizes(before);
            const Quality q = sizeOK ? measure() : current;
            if (sizeOK && q.concave <= current.concave
             && q.minTet >= minAllowedTetQuality && q.angle <= best.angle + drift
             && (lap || q.score < current.score))
            {
                if (usedFallback) ++fallbackAccepted;
                current = q;
                accepted = true;
                break;
            }
            // Moving the vertices also moves the two cell centres.
            // Test the opposite displacement if the angle grows.
            if (!lap && scale > 0)
            {
                scale = -scale;
                continue;
            }
            scale = mag(scale);
            scale *= laplacianBacktrackingFactor;
            if (lap && scale*laplacianRelaxFactor < laplacianMinRelaxFactor) break;
        }
        if (!accepted)
        {
            const_cast<pointField&>(mesh.points()) = before;
            mesh.clearGeom();
            ortho = beforeOrtho;
            skew = beforeSkew;
        }
        if (lap)
        {
            // Reduce relaxation where the worst incident face deteriorates.
            // Recover slowly after successful local corrections.
            scalarField oldMin(mesh.nPoints(), 1), newMin(mesh.nPoints(), 1);
            const faceList& faces = mesh.faces();
            forAll(faces, f)
            {
                forAll(faces[f], i)
                {
                    const label p = faces[f][i];
                    oldMin[p] = min(oldMin[p], beforeOrtho[f]);
                    newMin[p] = min(newMin[p], ortho[f]);
                }
            }
            syncTools::syncPointList(mesh, oldMin, minEqOp<scalar>(), scalar(1));
            syncTools::syncPointList(mesh, newMin, minEqOp<scalar>(), scalar(1));
            forAll(delta, p)
            {
                if (magSqr(delta[p]) <= VSMALL) continue;
                gain[p] = !accepted || newMin[p] < oldMin[p] - SMALL
                    ? max(0.1, 0.5*gain[p]) : min(1.0, 1.1*gain[p]);
            }
        }
        skipRotation = !lap && !accepted;
        if (lap && !accepted && stalled > 0)
        {
            reason = "localRejected";
            break;
        }
        if (!lap)
            rotation = min(maxRotationAngleDeg,
                max(maxRotationAngleDeg*1e-4, rotation*(accepted ? 1.01 : 0.5)));
        // Prefer a geometrically admissible state over a lower score
        // from an earlier mesh with residual concavities.
        const bool valid = admissible(current);
        const bool bestValid = admissible(best);
        if ((valid && !bestValid) || (valid == bestValid && current.score < best.score)
         || reached(current))
        {
            bestIter = iter;
            best = current;
            bestPoints = mesh.points();
            stalled = 0;
        }
        else ++stalled;
        Info << "Iteration " << iter << (lap ? " local" : " rotation")
             << " scale " << (accepted ? scale : 0) << " max " << current.angle
             << " above " << current.above << " rms " << current.rms
             << " best " << best.angle;
        Info << " skew " << current.maxSkew;
        Info << endl;
        if (maxStalled > 0 && stalled >= maxStalled)
        {
            reason = "stagnation";
            break;
        }
    }
    const_cast<pointField&>(mesh.points()) = bestPoints;
    mesh.clearGeom();
    // checkMesh also requires a common triangulation on both sides.
    // Run this more expensive test on the restored mesh, then only
    // after local repairs, not on every rotation trial.
    const auto checkTets = [&](labelHashSet& bad)
    {
        bad.clear();
        polyMeshTetDecomposition::checkFaceTets
        (
            mesh.poly(), polyMeshTetDecomposition::minTetQuality, false, &bad
        );
        return returnReduce(label(bad.size()), sumOp<label>());
    };
    labelHashSet bad;
    label remaining = checkTets(bad);
    Info << "Failed face tet checks before repair: " << remaining << endl;
    const scalar angleLimit = best.angle + drift;
    for (label pass = 0; remaining && pass < 8 && nSmoothIter > 0; ++pass)
    {
        const pointField before(mesh.points());
        if (continuous) beforeVolumes = mesh.cellVolumes();
        vectorField motion(mesh.nPoints(), vector::zero);
        scalarField weights(mesh.nPoints(), 0);
        for (const label f : bad.sortedToc())
        {
            const vector n = normalised(mesh.faceAreas()[f]);
            const point& centre = mesh.faceCentres()[f];
            for (const label p : mesh.faces()[f])
            {
                motion[p] += ((centre - before[p]) & n)*n;
                weights[p] += 1;
            }
        }
        syncTools::syncPointList(mesh, motion, plusEqOp<vector>(), vector::zero);
        syncTools::syncPointList(mesh, weights, plusEqOp<scalar>(), scalar(0));
        forAll(motion, p)
        {
            if (!weights[p]) continue;
            motion[p] /= weights[p];
            constrain(p, motion[p]);
        }

        // Prefer a small correction. Never trade a failed face for
        // another elsewhere, even if the global count decreases.
        bool repaired = false;
        for (scalar fraction = 0.125; fraction <= 1; fraction *= 2)
        {
            const_cast<pointField&>(mesh.points()) = before + fraction*motion;
            mesh.clearGeom();
            if (!limitSizes(before)) continue;
            const Quality q = measure();
            if (q.concave > best.concave || q.minTet < minAllowedTetQuality
             || q.angle > angleLimit) continue;
            labelHashSet trialBad;
            const label count = checkTets(trialBad);
            if (count >= remaining) continue;
            bool introduced = false;
            for (const label f : trialBad.sortedToc())
                if (!bad.found(f)) introduced = true;
            if (returnReduce(introduced, orOp<bool>())) continue;
            bad.transfer(trialBad);
            remaining = count;
            best = q;
            repaired = true;
            Info << "Local face tet repair fraction " << fraction
                 << ", remaining " << remaining << endl;
            break;
        }
        if (!repaired)
        {
            const_cast<pointField&>(mesh.points()) = before;
            mesh.clearGeom();
            break;
        }
    }
    Info << "Failed face tet checks after repair: " << remaining << endl;
    if (remaining) reason = "unresolvedFaceTets";
    else if (reached(best)) reason = "targetReached";
    Info << "Size-limited trials " << limitedTrials
         << ", unresolved " << sizeRejections << endl;
    if (continuous)
        Info << "Size-feasible trials with fractional motion "
             << fractionalTrials << endl;
    if (hybrid)
        Info << "Fallback trials " << fallbackTrials
             << ", size-feasible " << fallbackTrials - sizeRejections
             << ", accepted " << fallbackAccepted << endl;
    Info << "Saved max skewness " << best.maxSkew << endl;
    if (remaining || !admissible(best))
        WarningInFunction << "Saved mesh failed internal checks. Failed face tets: " << remaining
            << ", concave cells: "
            << best.concave << ", minimum signed tet: " << best.minTet
            << ". Run checkMesh before using this mesh." << endl;
    Info << "Stop reason " << reason << ", best iteration " << bestIter << endl;
    Info << "Restored best mesh: max " << best.angle << " deg, above target "
         << best.above << ", RMS excess " << best.rms
         << ", signed tet " << best.minTet << endl;
}


int main(int argc, char* argv[])
{
#include "setRootCase.H"
#include "createTime.H"
#include "createMesh.H"

    // Read the dictionary file (topoGridDict) from the "system" folder
    IOdictionary topoDict(IOobject("topoGridDict",
                                   runTime.system(),
                                   mesh,
                                   IOobject::MUST_READ,
                                   IOobject::NO_WRITE));

    const SmoothingControls controls(topoDict);

    scalar Ldef = 0.0;
    scalar maxTopo = 0.0;
    scalar noDeformLevel = 0.0;
    scalar alphaAll = 0.0;
    scalar zMin = 0.0;
    scalar zMax = 0.0;

    // Final aggregated and sorted source fields for interpolation
    scalarField globalPointsX;
    scalarField globalPointsY;
    scalarField globalPointsZ;
    scalarField globalDz;
    scalarField globalDx;
    scalarField globalDy;
    scalarField globalAreas;


    // Read the switch to deform the mesh
    const Switch deform = topoDict.lookupOrDefault<Switch>("deform", false);

    if (deform)
    {
        const word rasterFile = topoDict.lookup<word>("rasterFile");
        const scalar xVent = topoDict.lookupOrDefault<scalar>("xVent", 0.0);
        const scalar yVent = topoDict.lookupOrDefault<scalar>("yVent", 0.0);
        const scalar interpRelRadius =
            topoDict.lookupOrDefault<scalar>("interpRelRadius", 4.0);
        const scalar maxInterpRelRadius = topoDict.lookupOrDefault<scalar>
        (
            "maxInterpRelRadius", interpRelRadius
        );
        if (!(interpRelRadius > 0 && maxInterpRelRadius >= interpRelRadius))
        {
            FatalErrorInFunction
                << "Require 0 < interpRelRadius <= maxInterpRelRadius"
                << exit(FatalError);
        }
        const Switch saveSTL =
            topoDict.lookupOrDefault<Switch>("saveSTL", false);
        const Switch saveBinary =
            topoDict.lookupOrDefault<Switch>("saveBinary", false);
        const Switch checkMesh =
            topoDict.lookupOrDefault<Switch>("checkMesh", false);
        const Switch raiseTop =
            topoDict.lookupOrDefault<Switch>("raiseTop", true);
        const Switch orthogonalCorrection =
            topoDict.lookupOrDefault<Switch>("orthogonalCorrection", false);
        const scalar dist_rel1 =
            topoDict.lookupOrDefault<scalar>("dist_rel1", 0.1);
        const scalar dist_rel2 =
            topoDict.lookupOrDefault<scalar>("dist_rel2", 0.2);
        const scalar distC1 = topoDict.lookupOrDefault<scalar>("distC1", 0.0);
        const scalar distC2 = topoDict.lookupOrDefault<scalar>("distC2", 0.0);
        const scalar noDeformCoeff =
            topoDict.lookupOrDefault<scalar>("noDeformCoeff", 0.5);
        const scalar noDeformExp =
            topoDict.lookupOrDefault<scalar>("noDeformExp", 1.0);
        const Switch saveCrop =
            topoDict.lookupOrDefault<Switch>("saveCrop", false);
        const scalar coeffVertDeformation =
            topoDict.lookupOrDefault<scalar>("coeffVertDeformation", 1.0);

        // Optional flattening of the vertical displacement below z=0.
        // Near z=0 the local interpolated displacement is preserved; toward
        // the original global minimum mesh z it tends to the topographic
        // elevation at (flattenBottomX, flattenBottomY).
        const Switch flattenBottom =
            topoDict.lookupOrDefault<Switch>("flattenBottom", false);
        const scalar flattenBottomX =
            topoDict.lookupOrDefault<scalar>("flattenBottomX", 0.0);
        const scalar flattenBottomY =
            topoDict.lookupOrDefault<scalar>("flattenBottomY", 0.0);
        const scalar flattenBottomExp =
            topoDict.lookupOrDefault<scalar>("flattenBottomExp", 2.0);

        if (flattenBottom && flattenBottomExp <= SMALL)
        {
            FatalErrorInFunction << "flattenBottomExp must be greater than zero"
                                 << exit(FatalError);
        }

        scalar dzFlat = 0.0;

        scalarList zNeg, dxNeg, dyNeg;
        bool useNegDeformation = true;

        if (topoDict.found("zNeg") && topoDict.found("dxNeg")
            && topoDict.found("dyNeg"))
        {
            zNeg = topoDict.lookup<scalarList>("zNeg");
            dxNeg = topoDict.lookup<scalarList>("dxNeg");
            dyNeg = topoDict.lookup<scalarList>("dyNeg");

            // Ensure zNeg is sorted in decreasing order
            for (label i = 0; i < zNeg.size() - 1; ++i)
            {
                if (zNeg[i] < zNeg[i + 1])
                {
                    FatalErrorInFunction
                        << "zNeg list must be sorted in "
                           "decreasing order (less negative first)"
                        << exit(FatalError);
                }
            }

            if (zNeg.size() != dxNeg.size() || zNeg.size() != dyNeg.size())
            {
                FatalErrorInFunction
                    << "zNeg, dxNeg, and dyNeg must have the same size"
                    << exit(FatalError);
            }

            Info << "Read " << zNeg.size() << " negative deformation levels."
                 << endl;
        }
        else
        {
            Info << "Missing zNeg, dxNeg, or dyNeg in topoGridDict. Horizontal "
                    "deformation will be set to zero."
                 << endl;
            useNegDeformation = false;
        }

        Foam::fileName pathPrefix = "./constant/DEM/";
        Foam::fileName fullRasterFilePath = pathPrefix / rasterFile;

        Info << "Raster file specified: " << fullRasterFilePath << endl;

        std::ifstream file(fullRasterFilePath);
        if (!file.is_open())
        {
            FatalErrorInFunction
                << "Unable to open the raster file: " << fullRasterFilePath
                << exit(FatalError);
        }

        int ncols = 0, nrows = 0;
        double xllcorner = 0.0, yllcorner = 0.0, cellsize = 0.0;
        double NODATA_value = -9999.0;
        std::string line;

        while (std::getline(file, line))
        {
            std::istringstream iss(line);
            std::string key;
            iss >> key;

            if (key == "ncols" || key == "NCOLS") iss >> ncols;
            else if (key == "nrows" || key == "NROWS")
                iss >> nrows;
            else if (key == "xllcorner" || key == "XLLCORNER")
                iss >> xllcorner;
            else if (key == "yllcorner" || key == "YLLCORNER")
                iss >> yllcorner;
            else if (key == "cellsize" || key == "CELLSIZE")
                iss >> cellsize;
            else if (key == "NODATA_value" || key == "NODATA_VALUE")
                iss >> NODATA_value;
            if (key == "NODATA_value" || key == "NODATA_VALUE") break;
        }

        xllcorner -= xVent;
        yllcorner -= yVent;

        RectangularMatrix<double> elevation(nrows, ncols, 0.0);
        for (int i = 0; i < nrows; ++i)
        {
            std::getline(file, line);
            std::istringstream iss(line);
            for (int j = 0; j < ncols; ++j)
            {
                double value;
                iss >> value;
                if (value == NODATA_value) value = 0.0;
                elevation(nrows - 1 - i, j) = value;
            }
        }

        if (saveSTL)
        {
            if (Pstream::master())
            {
                label factor = 2;
                RectangularMatrix<double> elevationSubsampled =
                    subsampleMatrix(elevation, ncols, nrows, factor);
                scalar xllSubsampled(xllcorner + (0.5 * factor) * cellsize);
                scalar yllSubsampled(yllcorner + (0.5 * factor) * cellsize);
                scalar cellsizeSubsampled(factor * cellsize);
                word stlFileName(fullRasterFilePath);
                stlFileName.replace(".asc", ".stl");
                Info << "Saving STL file: " << stlFileName << endl;
                if (saveBinary)
                {
                    writeBinarySTL(stlFileName,
                                   elevationSubsampled,
                                   xllSubsampled,
                                   yllSubsampled,
                                   cellsizeSubsampled);
                }
                else
                {
                    writeSTL(stlFileName,
                             elevationSubsampled,
                             xllSubsampled,
                             yllSubsampled,
                             cellsizeSubsampled);
                }
                Info << "Saving completed" << endl;
            }
            label dummy = 0;
            reduce(dummy, sumOp<label>());
        }
        file.close();

        if (flattenBottom)
        {
            // Reference flat displacement: topographic elevation at the
            // user-selected point. Since the bottom reference surface is z=0,
            // this is also the vertical displacement to use as the deep,
            // laterally uniform limit.
            const scalar x_grid = (flattenBottomX - xllcorner) / cellsize - 0.5;
            const scalar y_grid = (flattenBottomY - yllcorner) / cellsize - 0.5;

            const label colIndex = static_cast<label>(floor(x_grid));
            const label rowIndex = static_cast<label>(floor(y_grid));

            if (colIndex >= 0 && colIndex < ncols - 1 && rowIndex >= 0
                && rowIndex < nrows - 1)
            {
                const scalar xLerp = x_grid - colIndex;
                const scalar yLerp = y_grid - rowIndex;

                const scalar v00 = elevation(rowIndex, colIndex);
                const scalar v01 = elevation(rowIndex, colIndex + 1);
                const scalar v10 = elevation(rowIndex + 1, colIndex);
                const scalar v11 = elevation(rowIndex + 1, colIndex + 1);

                dzFlat = v00 * (1 - xLerp) * (1 - yLerp)
                       + v01 * xLerp * (1 - yLerp) + v10 * (1 - xLerp) * yLerp
                       + v11 * xLerp * yLerp;

                Info << "flattenBottom enabled" << endl;
                Info << "flattenBottomX = " << flattenBottomX << endl;
                Info << "flattenBottomY = " << flattenBottomY << endl;
                Info << "flattenBottomExp = " << flattenBottomExp << endl;
                Info << "Deep flat vertical displacement dzFlat = " << dzFlat
                     << endl;
            }
            else
            {
                FatalErrorInFunction
                    << "flattenBottom point (" << flattenBottomX << ", "
                    << flattenBottomY << ") out of DEM bounds "
                    << "x_grid: " << x_grid << ", y_grid: " << y_grid
                    << ", colIndex: " << colIndex << ", rowIndex: " << rowIndex
                    << ", ncols: " << ncols << ", nrows: " << nrows
                    << exit(FatalError);
            }
        }

        scalar xMin = min(mesh.Cf().component(0)).value();
        scalar xMax = max(mesh.Cf().component(0)).value();
        reduce(xMin, minOp<scalar>());
        reduce(xMax, maxOp<scalar>());
        Info << "xMin = " << xMin << endl;
        Info << "xMax = " << xMax << endl;

        scalar yMin = min(mesh.Cf().component(1)).value();
        scalar yMax = max(mesh.Cf().component(1)).value();
        reduce(yMin, minOp<scalar>());
        reduce(yMax, maxOp<scalar>());
        Info << "yMin = " << yMin << endl;
        Info << "yMax = " << yMax << endl;

        // zMin/zMax from mesh are needed for Ldef calculation below
        zMin = min(mesh.Cf().component(2))
                   .value(); // Access zMin variable declared outside if block
        zMax = max(mesh.Cf().component(2))
                   .value(); // Access zMax variable declared outside if block
        reduce(zMin, minOp<scalar>());
        reduce(zMax, maxOp<scalar>());
        Info << "zMin = " << zMin << endl;
        Info << "zMax = " << zMax << endl;

        label patchID = -1;
        forAll(mesh.boundary(), patchi)
        {
            if (mesh.boundary()[patchi].name() == "top")
            {
                patchID = patchi;
                break;
            }
        }
        if (patchID == -1)
        {
            FatalErrorInFunction << "Patch 'top' not found in mesh. "
                                 << "Cannot apply top surface deformation."
                                 << exit(FatalError);
        }

        const fvPatch& patchTop = mesh.boundary()[patchID];
        Info << "Preparing local top face centers for global interpolation "
                "sources..."
             << endl;


        if (saveCrop)
        {
            if (Pstream::master())
            {
                Foam::fileName croppedDEMFile = pathPrefix / "DEMcropped.asc";
                generateCroppedDEM(elevation,
                                   xllcorner + xVent,
                                   yllcorner + yVent,
                                   cellsize,
                                   xVent,
                                   yVent,
                                   xMin,
                                   xMax,
                                   yMin,
                                   yMax,
                                   croppedDEMFile);
            }
            label dummy = 0;
            reduce(dummy, sumOp<label>());
        }

        Ldef = (0.5 * std::sqrt(sqr(xMax - xMin) + sqr(yMax - yMin)));
        Info << "Ldef = " << Ldef << endl;

        noDeformLevel = (noDeformCoeff * Ldef);
        Info << "noDeformCoeff = " << noDeformCoeff << endl;
        Info << "noDeformLevel = " << noDeformLevel << endl << endl;

        const vectorField& faceAreas = mesh.faceAreas();
        const vectorField& faceCentres = mesh.faceCentres();
        const scalarField magFaceAreas(mag(faceAreas));
        const faceList& faces = mesh.faces();
        const pointField& points = mesh.points();

        scalar zFlatten = great;
        forAll(points, pointi)
        {
            zFlatten = min(zFlatten, points[pointi].z());
        }
        reduce(zFlatten, minOp<scalar>());
        Info << "zFlatten = global minimum original mesh point z = " << zFlatten
             << endl;

        if (flattenBottom && zFlatten >= -SMALL)
        {
            FatalErrorInFunction
                << "flattenBottom requires at least one mesh point below z=0. "
                << "The global minimum mesh point z is " << zFlatten
                << exit(FatalError);
        }

        scalar minLenSqr = sqr(great);
        scalar maxLenSqr = -sqr(great);

        forAll(faces, facei)
        {
            const face& f = faces[facei];
            forAll(f, fp)
            {
                label fp1 = f.fcIndex(fp);
                scalar magSqrE = magSqr(points[f[fp]] - points[f[fp1]]);
                minLenSqr = min(minLenSqr, magSqrE);
                maxLenSqr = max(maxLenSqr, magSqrE);
            }
        }
        reduce(minLenSqr, minOp<scalar>());
        reduce(maxLenSqr, maxOp<scalar>());
        Info << "Min/max edge length = " << Foam::sqrt(minLenSqr) << " "
             << Foam::sqrt(maxLenSqr) << endl;

        scalar distThr = Foam::sqrt(minLenSqr);


        // Sample the raster at face centres near the reference plane.
        // Only ordinary processor patches split internal faces. Keep both
        // physical sides of cyclic interfaces, even when decomposed.
        const auto splitInternalFace = [&](const label fi)
            -> const processorPolyPatch*
        {
            if (fi < mesh.nInternalFaces()) return nullptr;
            const polyBoundaryMesh& patches = mesh.polyMesh::boundary();
            const polyPatch& pp = patches[patches.whichPatch(fi)];
            return isType<processorPolyPatch>(pp)
                ? &refCast<const processorPolyPatch>(pp) : nullptr;
        };
        labelList z0FaceIndices;
        forAll(faces, faceI)
        {
            if (mag(faceCentres[faceI].z()) < 1e-2 * distThr)
            {
                // Elevations, areas and normals share this ordering.
                const auto* pp = splitInternalFace(faceI);
                if (!pp || pp->owner()) z0FaceIndices.append(faceI);
            }
        }
        Sout << "Proc" << Pstream::myProcNo() << " z=0 faces (local) "
             << z0FaceIndices.size() << endl;

        scalarField bottomCentresX_local(z0FaceIndices.size());
        scalarField bottomCentresY_local(z0FaceIndices.size());
        scalarField bottomCentresZ_local(z0FaceIndices.size());
        scalarField bottomAreas_local(z0FaceIndices.size());
        scalarField bottomCentresDz_local(z0FaceIndices.size());

        forAll(z0FaceIndices, facei)
        {
            point pCentre = faceCentres[z0FaceIndices[facei]];

            // Get x, y coordinates of the point
            scalar x = pCentre.x();
            scalar y = pCentre.y();

            // Transform the point's coordinates into a grid coordinate system
            // where integer values correspond to cell centers.
            scalar x_grid = (x - xllcorner) / cellsize - 0.5;
            scalar y_grid = (y - yllcorner) / cellsize - 0.5;

            // The index of the bottom-left cell for interpolation is the
            // integer part.
            int colIndex = static_cast<int>(floor(x_grid));
            int rowIndex = static_cast<int>(floor(y_grid));


            // Check that the indices are within the matrix bounds for
            // interpolation.
            if (colIndex >= 0 && colIndex < ncols - 1 && rowIndex >= 0
                && rowIndex < nrows - 1)
            {
                // The fractional part is the weight for the interpolation.
                scalar xLerp = x_grid - colIndex;
                scalar yLerp = y_grid - rowIndex;

                // Get the four surrounding elevation values.
                scalar v00 = elevation(rowIndex, colIndex);
                scalar v01 = elevation(rowIndex, colIndex + 1);
                scalar v10 = elevation(rowIndex + 1, colIndex);
                scalar v11 = elevation(rowIndex + 1, colIndex + 1);

                // Bilinear interpolation
                scalar zInterp =
                    v00 * (1 - xLerp) * (1 - yLerp) + v01 * xLerp * (1 - yLerp)
                    + v10 * (1 - xLerp) * yLerp + v11 * xLerp * yLerp;

                bottomCentresX_local[facei] =
                    faceCentres[z0FaceIndices[facei]].x();
                bottomCentresY_local[facei] =
                    faceCentres[z0FaceIndices[facei]].y();
                bottomCentresZ_local[facei] =
                    faceCentres[z0FaceIndices[facei]].z();
                bottomAreas_local[facei] = magFaceAreas[z0FaceIndices[facei]];
                bottomCentresDz_local[facei] =
                    zInterp - faceCentres[z0FaceIndices[facei]].z();
            }
            else
            {
                FatalErrorInFunction
                    << "Coordinates (" << x << ", " << y
                    << ") out of DEM bounds " << "x_grid: " << x_grid
                    << ", y_grid: " << y_grid << ", "
                    << "colIndex: " << colIndex << ", rowIndex: " << rowIndex
                    << ", " << "ncols: " << ncols << ", nrows: " << nrows
                    << exit(FatalError);
            }
        }

        // Aggregate Z=0 face center data from all processors for initial point
        // interpolation

        // Create list with nproc fields for CentresX
        List<scalarField> allProcBottomCentresX(Pstream::nProcs());
        allProcBottomCentresX[Pstream::myProcNo()] = bottomCentresX_local;
        Pstream::gatherList<scalarField>(allProcBottomCentresX);
        Pstream::scatterList<scalarField>(allProcBottomCentresX);

        // Create list with nproc fields for CentresY
        List<scalarField> allProcBottomCentresY(Pstream::nProcs());
        allProcBottomCentresY[Pstream::myProcNo()] = bottomCentresY_local;
        Pstream::gatherList<scalarField>(allProcBottomCentresY);
        Pstream::scatterList<scalarField>(allProcBottomCentresY);

        // Create list with nproc fields for CentresZ
        List<scalarField> allProcBottomCentresZ(Pstream::nProcs());
        allProcBottomCentresZ[Pstream::myProcNo()] = bottomCentresZ_local;
        Pstream::gatherList<scalarField>(allProcBottomCentresZ);
        Pstream::scatterList<scalarField>(allProcBottomCentresZ);

        // Create list with nproc fields for CentresDz
        List<scalarField> allProcBottomCentresDz(Pstream::nProcs());
        allProcBottomCentresDz[Pstream::myProcNo()] = bottomCentresDz_local;
        Pstream::gatherList<scalarField>(allProcBottomCentresDz);
        Pstream::scatterList<scalarField>(allProcBottomCentresDz);

        // Create list with nproc fields for CentresAreas
        List<scalarField> allProcBottomAreas(Pstream::nProcs());
        allProcBottomAreas[Pstream::myProcNo()] = bottomAreas_local;
        Pstream::gatherList<scalarField>(allProcBottomAreas);
        Pstream::scatterList<scalarField>(allProcBottomAreas);

        // Create the global fields
        scalarField globalBottomCentresX_agg;
        scalarField globalBottomCentresY_agg;
        scalarField globalBottomCentresZ_agg;
        scalarField globalBottomCentresDz_agg;
        scalarField globalBottomCentresAreas_agg;

        for (label i = 0; i < Pstream::nProcs(); ++i)
        {
            globalBottomCentresX_agg.append(allProcBottomCentresX[i]);
            globalBottomCentresY_agg.append(allProcBottomCentresY[i]);
            globalBottomCentresZ_agg.append(allProcBottomCentresZ[i]);
            globalBottomCentresDz_agg.append(allProcBottomCentresDz[i]);
            globalBottomCentresAreas_agg.append(allProcBottomAreas[i]);
        }

        Info << "Aggregated z=0 face centers: "
             << globalBottomCentresAreas_agg.size() << endl;

        // Estimate horizontal corrections from the lifted surface normals.
        pointField z0Points_deformedZ(mesh.points());
        scalarField z0Points_areas(mesh.points().size());

        // STEP 2a: Deform Z for z=0 mesh points only (preliminary step)
        // This loop calculates only the vertical deformation (Dz) for points at
        // z=0 and updates their Z-coordinate in z0Points_deformedZ.
        Info << "Performing preliminary Z-deformation for local z=0 mesh "
                "points..."
             << endl;

        label localNumZ0Points = 0;

        // Normalize the contribution of points shared across ranks.
        const labelList nProcsPerMeshPoint = countProcessorsPerMeshPoint(mesh);
        scalarField radius(mesh.nPoints(), interpRelRadius);
        const auto interpolateGround = [&](const label p)
        {
            const auto result = inverseDistanceInterpolationDzBottom
            (
                points[p], globalBottomCentresX_agg, globalBottomCentresY_agg,
                globalBottomCentresDz_agg, globalBottomCentresAreas_agg,
                radius[p], distThr
            );
            z0Points_deformedZ[p].z() = result.first();
            z0Points_areas[p] = result.second();
        };
        forAll(points, p)
        {
            z0Points_deformedZ[p].z() = 0;
            z0Points_areas[p] = 0;
            if (mag(points[p].z()) < 1e-2 * distThr)
            {
                interpolateGround(p);
                ++localNumZ0Points;
            }
        }

        if (maxInterpRelRadius > interpRelRadius)
        {
            // Compare the normal gap between diagonal midpoints with the
            // projected height of the original first layer. Both are lengths.
            labelList ground;
            for (const label fi : z0FaceIndices)
            {
                const face& f = faces[fi];
                if (fi < mesh.nInternalFaces() || f.size() != 4) continue;
                if (splitInternalFace(fi)) continue;
                bool onPlane = true;
                for (const label p : f)
                    if (mag(points[p].z()) >= 1e-2 * distThr) onPlane = false;
                if (onPlane) ground.append(fi);
            }

            for (label pass = 1; ; ++pass)
            {
                scalarField increment(mesh.nPoints(), 0);
                label flagged = 0;
                for (const label fi : ground)
                {
                    const face& f = faces[fi];
                    const pointField& q = z0Points_deformedZ;
                    const vector n = (q[f[2]]-q[f[0]]) ^ (q[f[3]]-q[f[1]]);
                    const vector gap = 0.5*((q[f[0]]-q[f[1]]) + (q[f[2]]-q[f[3]]));
                    const scalar height = 2*mag
                    (
                        mesh.cellCentres()[mesh.faceOwner()[fi]].z()
                      - faceCentres[fi].z()
                    );
                    if (mag(gap & n) <= height*mag(n.z())) continue;
                    ++flagged;
                    for (const label p : f)
                        if (radius[p] < maxInterpRelRadius) increment[p] = 1;
                }
                reduce(flagged, sumOp<label>());
                syncTools::syncPointList(mesh, increment, maxEqOp<scalar>(), scalar(0));
                for (label ring = 0; ring < 2; ++ring)
                {
                    scalarField next(increment);
                    for (const label fi : ground)
                    {
                        const face& f = faces[fi];
                        forAll(f, i)
                        {
                            const label p = f[i], r = f[f.fcIndex(i)];
                            next[p] = max(next[p], 0.5*increment[r]);
                            next[r] = max(next[r], 0.5*increment[p]);
                        }
                    }
                    syncTools::syncPointList(mesh, next, maxEqOp<scalar>(), scalar(0));
                    increment.transfer(next);
                }
                label changed = 0;
                forAll(radius, p)
                {
                    const scalar value = min(maxInterpRelRadius, radius[p]+increment[p]);
                    if (value <= radius[p]) continue;
                    radius[p] = value;
                    interpolateGround(p);
                    ++changed;
                }
                reduce(changed, sumOp<label>());
                Info << "Adaptive pass " << pass << ": flagged " << flagged
                     << ", updated point copies " << changed << endl;
                if (!changed) break;
            }
            scalar count = 0, modified = 0, total = 0;
            forAll(radius, p)
            {
                if (mag(points[p].z()) >= 1e-2 * distThr) continue;
                const scalar weight = 1/scalar(nProcsPerMeshPoint[p]);
                count += weight;
                total += weight*radius[p];
                if (radius[p] > interpRelRadius) modified += weight;
            }
            reduce(count, sumOp<scalar>());
            reduce(total, sumOp<scalar>());
            reduce(modified, sumOp<scalar>());
            Info << "Adaptive terrain points " << modified << " / " << count
                 << ", mean radius " << total/max(count,small) << endl;
        }

        Info << "sum(globalDzFace) " << sum(globalBottomCentresDz_agg) << endl;
        Info << "sum(globalAreasFace) " << sum(globalBottomCentresAreas_agg)
             << endl;


        // STEP 2b: Calculate Orthogonal Correction (Dx/Dy) for Z=0 Faces using
        // Z-deformed points
        // We generate the dx/dy for FACES based on the *deformed*
        // z0Points. These will be aggregated and then interpolated to z=0 MESH
        // POINTS.

        scalarField dxFaceNormals_local(z0FaceIndices.size());
        scalarField dyFaceNormals_local(z0FaceIndices.size());

        if (orthogonalCorrection)
        {
            Info << "Calculating orthogonal correction Dx/Dy for z=0 faces "
                    "using Z-deformed points..."
                 << endl;
            // Calculate face normals using the z0Points_deformedZ for
            // connectivity
            forAll(z0FaceIndices, facei)
            {
                const face& f = faces[z0FaceIndices[facei]];

                // Using the calculateFlatness logic with
                // z0Points_deformedZ
                point pAvg = Zero;
                forAll(f, fp)
                {
                    pAvg += z0Points_deformedZ[f[fp]];
                } // Use deformed Z points
                pAvg /= f.size();

                vector sumA = Zero;
                forAll(f, fp)
                {
                    const point& p = z0Points_deformedZ[f[fp]];
                    const point& pNext = z0Points_deformedZ[f.nextLabel(fp)];
                    const vector a = (pNext - p) ^ (pAvg - p);
                    sumA += a;
                }
                const vector sumAHat = normalised(sumA);

                if (sumAHat.z() < 0.0)
                {
                    dxFaceNormals_local[facei] = -sumAHat.x();
                    dyFaceNormals_local[facei] = -sumAHat.y();
                }
                else
                {
                    dxFaceNormals_local[facei] = sumAHat.x();
                    dyFaceNormals_local[facei] = sumAHat.y();
                }
            }
        }
        else
        {
            dxFaceNormals_local = 0.0;
            dyFaceNormals_local = 0.0;
        }

        // Aggregate Dx interpolated from face normals
        List<scalarField> allProcFaceDxNormals(Pstream::nProcs());
        allProcFaceDxNormals[Pstream::myProcNo()] = dxFaceNormals_local;
        Pstream::gatherList<scalarField>(allProcFaceDxNormals);
        Pstream::scatterList<scalarField>(allProcFaceDxNormals);

        // Aggregate Dy interpolated from face normals
        List<scalarField> allProcFaceDyNormals(Pstream::nProcs());
        allProcFaceDyNormals[Pstream::myProcNo()] = dyFaceNormals_local;
        Pstream::gatherList<scalarField>(allProcFaceDyNormals);
        Pstream::scatterList<scalarField>(allProcFaceDyNormals);

        scalarField globalFaceCentresDx_agg;
        scalarField globalFaceCentresDy_agg;
        for (label i = 0; i < Pstream::nProcs(); ++i)
        {
            globalFaceCentresDx_agg.append(allProcFaceDxNormals[i]);
            globalFaceCentresDy_agg.append(allProcFaceDyNormals[i]);
        }
        Info << "Aggregated z=0 face Dx/Dy (from deformed Z-points) count: "
             << globalFaceCentresDx_agg.size() << endl;

        // Build the local interpolation sources before gathering them.
        label localNumTopCenters = patchTop.size();
        List<InterpolationSource> rawSources(localNumZ0Points
                                             + localNumTopCenters);

        // Index to fill rawSources sequentially
        label currentRawSourcesIdx = 0;

        // Start with points on the reference plane.
        Info << "Populating rawSources with z=0 mesh points (final Dz, Dx, "
                "Dy)..."
             << endl;

        // Iterate over all LOCAL mesh points of this processor
        forAll(mesh.points(), pointi)
        {
            // Original mesh point (X,Y,Z original)
            point pEval_original = mesh.points()[pointi];

            if (mag(pEval_original.z()) < 1e-2 * distThr)
            {
                scalar dzValue = z0Points_deformedZ[pointi].z();
                scalar areaValue = z0Points_areas[pointi];

                scalar interpDx_z0 = 0.0;
                scalar interpDy_z0 = 0.0;
                if (orthogonalCorrection)
                {
                    Tuple2<scalar, scalar> dxdyResult =
                        inverseDistanceInterpolationDzBottom(
                            pEval_original,
                            globalBottomCentresX_agg,
                            globalBottomCentresY_agg,
                            globalFaceCentresDx_agg,
                            globalFaceCentresDy_agg,
                            radius[pointi],
                            distThr);
                    interpDx_z0 = dxdyResult.first();
                    interpDy_z0 = dxdyResult.second();
                }

                const scalar normFactor =
                    1.0 / scalar(nProcsPerMeshPoint[pointi]);

                InterpolationSource s;
                // X,Y,Z original for the source point
                s.pCoords = pEval_original;

                // The deformation value (delta Z)
                s.dz = dzValue;

                // Derived dx for z=0 points
                s.dx = interpDx_z0;

                // Derived dy for z=0 points
                s.dy = interpDy_z0;

                s.area = areaValue * normFactor;
                s.isTopCentre = false;

                rawSources[currentRawSourcesIdx++] = s;
            }
        }

        const label totalZ0PointsBeforeGlobalDeduplication =
            returnReduce(localNumZ0Points, sumOp<label>());

        Info << "Total z=0 points before global de-duplication (sum of local "
                "counts): "
             << totalZ0PointsBeforeGlobalDeduplication << endl;


        // Add top face centres after gathering the bottom displacements.
        if (raiseTop)
        {
            maxTopo = max(globalBottomCentresDz_agg);
        }
        else
        {
            maxTopo = 0.0;
        }

        // Iterate over local top faces of this processor
        forAll(patchTop, facei)
        {
            InterpolationSource s;
            s.pCoords =
                faceCentres[patchTop.start()
                            + facei]; // Original face center coordinates
            s.dz = maxTopo;
            s.dx = 0.0; // Top points have 0 horizontal deformation
            s.dy = 0.0;
            s.area = magFaceAreas[patchTop.start() + facei];
            s.isTopCentre = true;
            rawSources[currentRawSourcesIdx++] = s;
        }
        label numTopCenters = 0;
        for (label i = 0; i < rawSources.size(); ++i)
        {
            if (rawSources[i].isTopCentre) numTopCenters++;
        }
        const label totalTopPointsBeforeGlobalDeduplication =
            returnReduce(numTopCenters, sumOp<label>());

        Info << "Total top points before global de-duplication (sum of local "
                "counts): "
             << totalTopPointsBeforeGlobalDeduplication << endl;


        // Gather and sort all sources before interpolation.
        Info << "Aggregating local interpolation sources from all processors..."
             << endl;
        List<List<InterpolationSource>> allProcRawSources(Pstream::nProcs());
        allProcRawSources[Pstream::myProcNo()] = rawSources;

        Pstream::gatherList<List<InterpolationSource>>(allProcRawSources);
        Pstream::scatterList<List<InterpolationSource>>(allProcRawSources);

        label actualTotalAggregatedSources = 0;
        forAll(allProcRawSources, procI)
        {
            actualTotalAggregatedSources += allProcRawSources[procI].size();
        }
        Info << "Aggregation complete. Total number of sources before GLOBAL "
                "de-duplication: "
             << actualTotalAggregatedSources << endl;


        // Preserve fractional weights when combining shared point sources.
        List<InterpolationSource> finalGlobalSources(actualTotalAggregatedSources);
        label currentFinalIdx = 0;
        forAll(allProcRawSources, procI)
        {
            forAll(allProcRawSources[procI], srcI)
            {
                finalGlobalSources[currentFinalIdx++] =
                    allProcRawSources[procI][srcI];
            }
        }

        Info << "Combined all aggregated sources into a single list. Total "
                "count: "
             << finalGlobalSources.size() << endl;


        // Sort the combined list of sources in a canonical way
        // Criterio: isTopCentre (false prima di true), poi X, poi Y.
        Info << "Sorting global interpolation sources canonically "
                "(isTopCentre, then X, then Y)..."
             << endl;
        std::sort(finalGlobalSources.begin(),
                  finalGlobalSources.end(),
                  [](const InterpolationSource& a, const InterpolationSource& b)
                  {
                      if (a.isTopCentre != b.isTopCentre)
                          return a.isTopCentre < b.isTopCentre;
                      if (a.pCoords.x() != b.pCoords.x())
                          return a.pCoords.x() < b.pCoords.x();
                      return a.pCoords.y() < b.pCoords.y();
                  });
        Info << "Sorting complete." << endl;

        // Unpack the sorted sources for interpolation.
        globalPointsX.setSize(finalGlobalSources.size());
        globalPointsY.setSize(finalGlobalSources.size());
        globalPointsZ.setSize(finalGlobalSources.size());
        globalDz.setSize(finalGlobalSources.size());
        globalDx.setSize(finalGlobalSources.size());
        globalDy.setSize(finalGlobalSources.size());
        globalAreas.setSize(finalGlobalSources.size());

        forAll(finalGlobalSources, i)
        {
            globalPointsX[i] = finalGlobalSources[i].pCoords.x();
            globalPointsY[i] = finalGlobalSources[i].pCoords.y();
            globalPointsZ[i] = finalGlobalSources[i].pCoords.z();
            globalDz[i] = finalGlobalSources[i].dz;
            globalDx[i] = finalGlobalSources[i].dx;
            globalDy[i] = finalGlobalSources[i].dy;
            globalAreas[i] = finalGlobalSources[i].area;
        }

        Info << "Final global points for deformation (with fractional "
                "normalization): "
             << finalGlobalSources.size() << endl;

        pointField pDeform(0.0 * mesh.points());

        const label totalPoints = mesh.points().size();
        label maxTotalPoints = totalPoints;
        reduce(maxTotalPoints, maxOp<label>());

        label localCount = 0;
        scalar nextPctg(1.0);

        scalar dxMin_rel;
        scalar dxMax_rel;
        scalar dyMin_rel;
        scalar dyMax_rel;
        scalar xCoeff;
        scalar yCoeff;
        scalar distC;
        scalar distCoeff;
        scalar coeffHor;
        Tuple2<scalar, scalar> result;

        // Calculate alphaAll here, after globalDz/globalAreas are ready
        scalar gamma = 5.0;
        Info << "sum(globalAreas) " << sum(globalAreas) << endl;
        Info << "sum(globalDz) " << sum(globalDz) << endl;

        scalar dzMean(sum(globalAreas / sum(globalAreas) * globalDz));
        alphaAll = gamma / Ldef * max(mag(globalDz - dzMean));
        Info << "alpha " << alphaAll << endl;


        // Loop over all points in the mesh to interpolate deformation
        Info
            << "Starting point deformation interpolation for all mesh points..."
            << endl;
        forAll(pDeform, pointi)
        {
            localCount++;

            // The percentage is computed with respect to the maximum number
            // of points among all the processors
            scalar GlobalPercentage =
                100.0 * static_cast<scalar>(localCount) / maxTotalPoints;

            if (GlobalPercentage >= nextPctg)
            {
                Info << "Progress: " << nextPctg << "% completed." << endl;
                nextPctg += 1.0;
            }

            // Use original mesh point for evaluation
            point pEval = mesh.points()[pointi];

            scalar interpDz(0.0);
            scalar interpDx(0.0);
            scalar interpDy(0.0);
            point DeltaInterp;

            if (mag(pEval.z() - zMax) < 1e-2 * distThr)
            {
                interpDz = maxTopo;
                interpDx = 0.0;
                interpDy = 0.0;
            }
            else
            {
                if (pEval.z() < 1e-2 * distThr)
                {
                    Tuple2<scalar, scalar> negDeform =
                        interpolateNegDeformation(
                            pEval.z(), useNegDeformation, zNeg, dxNeg, dyNeg);
                    interpDx = negDeform.first();
                    interpDy = negDeform.second();

                    point pEval_2D = pEval;
                    // For points on or below the topography consider only (x,y)
                    pEval_2D.z() = 0.0;

                    result = inverseDistanceInterpolationDzBottom(
                        pEval_2D,
                        globalBottomCentresX_agg,
                        globalBottomCentresY_agg,
                        globalBottomCentresDz_agg,
                        globalBottomCentresAreas_agg,
                        radius[pointi],
                        distThr);
                    scalar dzLocal = result.first();

                    if (flattenBottom && pEval.z() < 0.0)
                    {
                        scalar s = pEval.z() / zFlatten;
                        s = min(1.0, max(0.0, s));

                        const scalar flattenWeight =
                            Foam::pow(1.0 - s, flattenBottomExp);

                        interpDz = flattenWeight * dzLocal
                                 + (1.0 - flattenWeight) * dzFlat;
                    }
                    else
                    {
                        interpDz = dzLocal;
                    }

                    // Normal components are dimensionless. At and below
                    // the terrain keep only the prescribed horizontal offsets.
                }
                else
                {
                    DeltaInterp =
                        inverseDistanceInterpolationDz(Ldef,
                                                       alphaAll,
                                                       coeffVertDeformation,
                                                       pEval,
                                                       globalPointsX,
                                                       globalPointsY,
                                                       globalPointsZ,
                                                       globalDz,
                                                       globalDx,
                                                       globalDy,
                                                       globalAreas,
                                                       distThr);

                    if (pEval.z() > noDeformLevel)
                    {
                        coeffHor = (zMax - pEval.z()) / (zMax - noDeformLevel);
                    }
                    else
                    {
                        coeffHor = 1.0;
                    }

                    coeffHor = Foam::pow(coeffHor, noDeformExp);

                    interpDx = DeltaInterp.x() * coeffHor;
                    interpDy = DeltaInterp.y() * coeffHor;
                    interpDz =
                        coeffHor * DeltaInterp.z() + (1.0 - coeffHor) * maxTopo;
                }
            }

            if (pEval.z() > 1e-2 * distThr)
            {
                dxMin_rel = (pEval.x() - xMin) / (xMax - xMin);
                dxMax_rel = (xMax - pEval.x()) / (xMax - xMin);
                dyMin_rel = (pEval.y() - yMin) / (yMax - yMin);
                dyMax_rel = (yMax - pEval.y()) / (yMax - yMin);

                if (distC2 > distC1)
                {
                    distC = Foam::sqrt(pow(pEval.x(), 2) + pow(pEval.y(), 2));
                    distCoeff = max(
                        0.0, min(1.0, (distC - distC1) / (distC2 - distC1)));
                }
                else
                {
                    distCoeff = 1.0;
                }

                xCoeff = min(distCoeff,
                             max(0.0,
                                 min(1.0,
                                     (min(dxMin_rel, dxMax_rel) - dist_rel1)
                                         / (dist_rel2 - dist_rel1))));
                yCoeff = min(distCoeff,
                             max(0.0,
                                 min(1.0,
                                     (min(dyMin_rel, dyMax_rel) - dist_rel1)
                                         / (dist_rel2 - dist_rel1))));

                pDeform[pointi].x() = xCoeff * interpDx * pEval.z();
                pDeform[pointi].y() = yCoeff * interpDy * pEval.z();
            }
            else
            {
                pDeform[pointi].x() = interpDx;
                pDeform[pointi].y() = interpDy;
            }
            pDeform[pointi].z() = interpDz;
        }
        Info << "Finished point deformation interpolation." << endl;

        // Calculate the new proposed point positions in a temporary field.
        // We are not modifying the mesh itself yet.
        tmp<pointField> tnewPoints = mesh.points() + pDeform;

        // Reconcile shared point positions using the component-wise maximum.
        syncTools::syncPointPositions(
            mesh, tnewPoints.ref(), maxEqOp<point>(), point::zero);

        // Now that the new positions are consistent, update the mesh.
        // We use movePoints, which is more robust than setPoints for this.
        mesh.movePoints(tnewPoints());

        Sout << "Proc" << Pstream::myProcNo() << " mesh updated" << endl;

        if (checkMesh)
        {
            const faceList& pFaces = mesh.faces();
            const pointField& pPts = mesh.points();
            const vectorField& pC = mesh.cellCentres();
            const labelList& pOwner = mesh.faceOwner();

            scalar minQ(1.0);

            forAll(z0FaceIndices, facei)
            {
                const face& f = pFaces[z0FaceIndices[facei]];
                scalar flatness = calculateFlatness(f, pPts);

                if (flatness < 0.98)
                {
                    Sout << "Proc" << Pstream::myProcNo() << " face " << facei
                         << " flatness " << flatness << endl;
                }

                label oCI = pOwner[z0FaceIndices[facei]];

                point oCc = pC[oCI];

                minQ = 1.0;

                forAll(f, faceBasePtI)
                {
                    minQ = minQuality(
                        mesh, oCc, z0FaceIndices[facei], true, faceBasePtI);
                }

                if (minQ < 1e-15)
                {
                    Sout << "Proc" << Pstream::myProcNo() << " face " << facei
                         << " minQ " << minQ << endl;
                    forAll(f, ip)
                    {
                        Sout << ip << " coord " << pPts[f[ip]] << endl;
                    }
                    Sout << " oCc " << oCc << endl;
                }
            }
        }
    }

    if (controls.enabled)
    {
        smoothMesh(mesh, controls);
    }

    const Switch shiftMinZToZero =
        topoDict.lookupOrDefault<Switch>("shiftMinZToZero", false);

    if (shiftMinZToZero)
    {
        scalar zMinFinal = great;

        const pointField& finalPoints = mesh.points();
        forAll(finalPoints, pointi)
        {
            zMinFinal = min(zMinFinal, finalPoints[pointi].z());
        }
        reduce(zMinFinal, minOp<scalar>());

        Info << "Shifting final mesh vertically so that global min(z) is 0"
             << endl;
        Info << "  - Global final min(z) before shift: " << zMinFinal << endl;
        Info << "  - Applied vertical shift: " << -zMinFinal << endl;

        pointField shiftedPoints(mesh.points());
        forAll(shiftedPoints, pointi)
        {
            shiftedPoints[pointi].z() -= zMinFinal;
        }

        syncTools::syncPointPositions(
            mesh, shiftedPoints, maxEqOp<point>(), point::zero);

        mesh.movePoints(shiftedPoints);

        scalar zMinCheck = great;
        const pointField& shiftedCheckPoints = mesh.points();
        forAll(shiftedCheckPoints, pointi)
        {
            zMinCheck = min(zMinCheck, shiftedCheckPoints[pointi].z());
        }
        reduce(zMinCheck, minOp<scalar>());

        Info << "  - Global final min(z) after shift: " << zMinCheck << endl;
    }

    Info << "Writing new mesh" << endl;
    mesh.setInstance("constant");
    mesh.write();

    Info << nl << "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
         << "  ClockTime = " << runTime.elapsedClockTime() << " s" << nl
         << endl;

    Info << "End\n" << endl;
    return 0;
}

// ************************************************************************* //
