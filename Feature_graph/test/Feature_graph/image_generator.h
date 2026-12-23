// used by test_cube_random_rotation.cpp

#ifndef IMAGE_GENERATOR_H
#define IMAGE_GENERATOR_H

#include <CGAL/Image_3.h>

// unsigned char image generator for a cube
CGAL::Image_3 create_cube_image(std::size_t xdim, std::size_t ydim, std::size_t zdim, double radius = .3,
                                double vx = 1.0, double vy = 1.0, double vz = 1.0)
{
  using CGAL::IMAGEIO::static_evaluate;
  CGAL::_image* im = _createImage(xdim, ydim, zdim, 1,
                                  vx, vy, vz, 1,
                                  CGAL::WK_FIXED, CGAL::SGN_UNSIGNED);
  std::size_t i, j, k;
  double x, y, z;
  const double mid = static_cast<double>(xdim);
  const double mjd = static_cast<double>(ydim);
  const double mkd = static_cast<double>(zdim);
  double upper_bound = 0.5 + radius;
  double lower_bound = 0.5 - radius;
  for (k = 0; k < zdim; k++)
    for (j = 0; j < ydim; j++)
      for (i = 0; i < xdim; i++)
      {
        x = i / mid; y = j / mjd; z = k / mkd;
        double value = 1;
        value *= (x > lower_bound && x < upper_bound) ? 1 : 0;
        value *= (y > lower_bound && y < upper_bound) ? 1 : 0;
        value *= (z > lower_bound && z < upper_bound) ? 1 : 0;
        static_evaluate<unsigned char>(im, i, j, k) = static_cast<unsigned char>(value);
      }
  return CGAL::Image_3(im);
}

// apply a rotation matrix
template <typename FT, typename Vector_3>
Vector_3 rotate_vector_around(const FT& yaw, const FT& pitch, const FT& roll,
                              Vector_3 vector, const Vector_3& center)
{
  vector -= center;
  const FT cy = cos(yaw), sy = sin(yaw);
  const FT cp = cos(pitch), sp = sin(pitch);
  const FT cr = cos(roll), sr = sin(roll);
  return Vector_3(
     vector[0] * (cy*cp) + vector[1] * (cy*sp*sr-sy*cr) + vector[2] * (cy*sp*cr+sy*sr),
     vector[0] * (sy*cp) + vector[1] * (sy*sp*sr+cy*cr) + vector[2] * (sy*sp*cr-cy*sr),
     vector[0] * (-sp)   + vector[1] * (cp*sr)          + vector[2] * (cp*cr)
  ) + center;
}

// apply the transpose of the rotation matrix
template <typename FT, typename Vector_3>
Vector_3 reverse_rotate_vector_around(const FT& yaw, const FT& pitch, const FT& roll,
                                      Vector_3 vector, const Vector_3& center)
{
  vector -= center;
  const FT cy = cos(yaw), sy = sin(yaw);
  const FT cp = cos(pitch), sp = sin(pitch);
  const FT cr = cos(roll), sr = sin(roll);
  return Vector_3(
    vector[0] * (cy*cp) + vector[1] * (sy*cp) + vector[2] * (-sp),
    vector[0] * (cy*sp*sr-sy*cr) + vector[1] * (sy*sp*sr+cy*cr) + vector[2] * cp*sr,
    vector[0] * (cy*sp*cr+sy*sr) + vector[1] * (sy*sp*cr-cy*sr) + vector[2] * cp*cr
  ) + center;
}

template <typename Vector_3>
void image_point_to_world(const Vector_3& voxel_size, const Vector_3& translation, Vector_3& point)
{
  point = Vector_3(
    point[0] * voxel_size[0] + translation[0],
    point[1] * voxel_size[1] + translation[1],
    point[2] * voxel_size[2] + translation[2]
  );
}

template <typename Vector_3>
void image_point_to_world(const CGAL::_image* image_ptr, Vector_3& point)
{
  image_point_to_world(Vector_3(image_ptr->vx, image_ptr->vy, image_ptr->vz),
                       Vector_3(image_ptr->tx, image_ptr->ty, image_ptr->tz),
                       point);
}

template <typename Vector_3>
void image_point_to_world(const CGAL::Image_3& image, Vector_3& point)
{
  image_point_to_world(Vector_3(image.vx(), image.vy(), image.vz()),
                       Vector_3(image.tx(), image.ty(), image.tz()),
                       point);
}

template <typename Vector_3>
void world_point_to_image(const Vector_3& voxel_size, const Vector_3& translation, Vector_3& point)
{
  point = Vector_3(
    (point[0] - translation[0]) / voxel_size[0],
    (point[1] - translation[1]) / voxel_size[1],
    (point[2] - translation[2]) / voxel_size[2]
  );
}

template <typename Vector_3>
void world_point_to_image(const CGAL::_image* image_ptr, Vector_3& point)
{
  world_point_to_image(Vector_3(image_ptr->vx, image_ptr->vy, image_ptr->vz),
                       Vector_3(image_ptr->tx, image_ptr->ty, image_ptr->tz),
                       point);
}

template <typename Vector_3>
void world_point_to_image(const CGAL::Image_3& image, Vector_3& point)
{
  world_point_to_image(Vector_3(image.vx(), image.vy(), image.vz()),
                       Vector_3(image.tx(), image.ty(), image.tz()),
                       point);
}

// nearest neighbor resampling for the rotation of the image
template <typename Word, typename K>
CGAL::Image_3 rotate_image(const CGAL::Image_3& image,
                          const typename K::FT& yaw, const typename K::FT& pitch, const typename K::FT& roll,
                          const typename K::Vector_3& center)
{
  using FT = typename K::FT;
  using Vector_3 = typename K::Vector_3;
  const std::size_t& xdim = image.xdim();
  const std::size_t& ydim = image.ydim();
  const std::size_t& zdim = image.zdim();

  std::array<FT, 3> min_point = {std::numeric_limits<FT>::max(), std::numeric_limits<FT>::max(), std::numeric_limits<FT>::max()};
  std::array<FT, 3> max_point = {std::numeric_limits<FT>::lowest(), std::numeric_limits<FT>::lowest(), std::numeric_limits<FT>::lowest()};
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
      {
        // bbox corner
        Vector_3 current_point(
          i == 0 ? 0 : static_cast<FT>(xdim+1),
          j == 0 ? 0 : static_cast<FT>(ydim+1),
          k == 0 ? 0 : static_cast<FT>(zdim+1)
        );
        image_point_to_world(image, current_point);
        Vector_3 rotated_point = rotate_vector_around(yaw, pitch, roll, current_point, center);
        for (int d = 0; d < 3; d++)
        {
          min_point[d] = std::min(min_point[d], rotated_point[d]);
          max_point[d] = std::max(max_point[d], rotated_point[d]);
        }
      }
  std::array<FT, 3> min_point_image = min_point;
  std::array<FT, 3> max_point_image = max_point;
  world_point_to_image(image, min_point_image);
  world_point_to_image(image, max_point_image);
  const std::size_t& xdim_new = static_cast<std::size_t>(max_point_image[0] - min_point_image[0] + 1.0); // ceil
  const std::size_t& ydim_new = static_cast<std::size_t>(max_point_image[1] - min_point_image[1] + 1.0); // ceil
  const std::size_t& zdim_new = static_cast<std::size_t>(max_point_image[2] - min_point_image[2] + 1.0); // ceil

  const CGAL::_image* src_im = image.image();

  CGAL::_image* res_im = _createImage(xdim_new, ydim_new, zdim_new, 1,
                                image.vx(), image.vy(), image.vz(), 1,
                                CGAL::WK_FIXED, CGAL::SGN_UNSIGNED);

  std::fill_n(static_cast<Word*>(res_im->data), xdim_new*ydim_new*zdim_new, static_cast<Word>(0));

  res_im->tx = static_cast<float>(min_point[0]);
  res_im->ty = static_cast<float>(min_point[1]);
  res_im->tz = static_cast<float>(min_point[2]);

  // fill in reverse: for each voxel in the new image,
  // compute its corresponding location in the original image after inverse rotation
  using CGAL::IMAGEIO::static_evaluate;
  for (std::size_t z = 0; z < zdim_new; z++)
    for (std::size_t y = 0; y < ydim_new; y++)
      for (std::size_t x = 0; x < xdim_new; x++)
      {
        // voxel center
        Vector_3 current_point(
          static_cast<FT>(x) + 0.5,
          static_cast<FT>(y) + 0.5,
          static_cast<FT>(z) + 0.5
        );
        image_point_to_world(res_im, current_point);
        Vector_3 rotated_point = reverse_rotate_vector_around(yaw, pitch, roll, current_point, center);
        world_point_to_image(image, rotated_point);
        if (rotated_point[0] < 0 || rotated_point[0] >= xdim ||
            rotated_point[1] < 0 || rotated_point[1] >= ydim ||
            rotated_point[2] < 0 || rotated_point[2] >= zdim)
        {
          static_evaluate<Word>(res_im, x, y, z) = 0;
        }
        else
        {
          static_evaluate<Word>(res_im, x, y, z) = static_evaluate<Word>(src_im,
                static_cast<std::size_t>(rotated_point[0]),
                static_cast<std::size_t>(rotated_point[1]),
                static_cast<std::size_t>(rotated_point[2])
          );
        }
      }

  return CGAL::Image_3(res_im);
}


// unsigned char image generator for a rotated cube (sample once, not twice)
template <typename K>
CGAL::Image_3 create_rotated_cube_image(
  std::size_t xdim, std::size_t ydim, std::size_t zdim, double radius,
  double vx, double vy, double vz,
  const typename K::FT& yaw, const typename K::FT& pitch, const typename K::FT& roll,
  const typename K::Vector_3& rotation_center)
{
  // rotate the coordinates for a parametric cube centered inside a box (0,0,0) to (vx*xdim, vy*ydim, vz*zdim) with radius the half-length of the cube sides in proportion of the box dimensions (can be cuboid)
  using FT = typename K::FT;
  using Vector_3 = typename K::Vector_3;
  using CGAL::IMAGEIO::static_evaluate;
  std::array<FT, 3> min_image_point = {std::numeric_limits<FT>::max(), std::numeric_limits<FT>::max(), std::numeric_limits<FT>::max()};
  std::array<FT, 3> max_image_point = {std::numeric_limits<FT>::lowest(), std::numeric_limits<FT>::lowest(), std::numeric_limits<FT>::lowest()};
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      for (int k = 0; k < 2; k++)
      {
        // bbox corner
        Vector_3 current_point(
          i == 0 ? 0 : static_cast<FT>(vx*xdim),
          j == 0 ? 0 : static_cast<FT>(vy*ydim),
          k == 0 ? 0 : static_cast<FT>(vz*zdim)
        );
        Vector_3 rotated_point = rotate_vector_around(yaw, pitch, roll, current_point, rotation_center);
        for (int d = 0; d < 3; d++)
        {
          min_image_point[d] = std::min(min_image_point[d], rotated_point[d]);
          max_image_point[d] = std::max(max_image_point[d], rotated_point[d]);
        }
      }
  const std::size_t& xdim_new = static_cast<std::size_t>((max_image_point[0] - min_image_point[0]) / vx + 1); // ceil
  const std::size_t& ydim_new = static_cast<std::size_t>((max_image_point[1] - min_image_point[1]) / vy + 1); // ceil
  const std::size_t& zdim_new = static_cast<std::size_t>((max_image_point[2] - min_image_point[2]) / vz + 1); // ceil
  CGAL::_image* im = _createImage(xdim_new, ydim_new, zdim_new, 1,
                                  vx, vy, vz, 1,
                                  CGAL::WK_FIXED, CGAL::SGN_UNSIGNED);
  im->tx = static_cast<float>(min_image_point[0]);
  im->ty = static_cast<float>(min_image_point[1]);
  im->tz = static_cast<float>(min_image_point[2]);
  std::size_t i, j, k;
  double x, y, z;
  double upper_parametric_bound = 0.5 + radius;
  double lower_parametric_bound = 0.5 - radius;
  for (k = 0; k < zdim_new; k++)
    for (j = 0; j < ydim_new; j++)
      for (i = 0; i < xdim_new; i++)
      {
        // voxel center
        Vector_3 current_point(
          static_cast<FT>(i) + 0.5,
          static_cast<FT>(j) + 0.5,
          static_cast<FT>(k) + 0.5
        );
        image_point_to_world(im, current_point);
        Vector_3 rotated_point = reverse_rotate_vector_around(yaw, pitch, roll, current_point, rotation_center);
        world_point_to_image(Vector_3(vx, vy, vz),
                             Vector_3(0,0,0),
                             rotated_point);
        Vector_3 parametric_rotated_point(
          rotated_point[0] / xdim,
          rotated_point[1] / ydim,
          rotated_point[2] / zdim
        );
        double value = 1;
        for (int d = 0; d < 3; d++)
          if (parametric_rotated_point[d] <= lower_parametric_bound || parametric_rotated_point[d] >= upper_parametric_bound)
            value = 0;
        static_evaluate<unsigned char>(im, i, j, k) = static_cast<unsigned char>(value);
      }
  return CGAL::Image_3(im);
}

#endif // IMAGE_GENERATOR_H