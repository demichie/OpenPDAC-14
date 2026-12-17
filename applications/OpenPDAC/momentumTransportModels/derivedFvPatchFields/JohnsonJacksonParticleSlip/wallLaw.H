#ifndef PDAC_WALL_LAW_H
#define PDAC_WALL_LAW_H
namespace pdacWall
{
// s = tangential cell speed. Return wall speed / cell speed.
// A = dynamic shear viscosity / face distance, K = collision coefficient,
// Y = compressive contact load times wall friction coefficient.
// Exact stick and slip for dry Coulomb contact.
template<class T>
inline T ratio(T s, T A, T K, T Y)
{
    if (A + K == 0) return Y > 0 ? 0 : 1;
    if (Y == 0) return A / (A + K);
    if (A * s <= Y) return 0;
    return (A * s - Y) / ((A + K) * s);
}
}
#endif
