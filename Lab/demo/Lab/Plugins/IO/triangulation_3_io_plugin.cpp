#include <CGAL/IO/io.h>
#include <CGAL/Three/Three.h>
#include <CGAL/Three/CGAL_Lab_io_plugin_interface.h>
#include "T3_type.h"
#include <iostream>
#include <fstream>
#include <vector>
#include "Scene_triangulation_3_item.h"

class Triangulation_3_io_plugin :
    public QObject,
    public CGAL::Three::CGAL_Lab_io_plugin_interface
{
  Q_OBJECT
  Q_INTERFACES(CGAL::Three::CGAL_Lab_io_plugin_interface)
  Q_PLUGIN_METADATA(IID "com.geometryfactory.CGALLab.IOPluginInterface/1.90" FILE "triangulation_3_io_plugin.json")

public:

  QString name() const override{ return "triangulation_3_io_plugin"; }

  QString nameFilters() const override{ return "T3 files(*.ascii.cgal);;T3 binary files (*.binary.cgal)"; }


  bool canLoad(QFileInfo) const override{ return true; }

  QList<CGAL::Three::Scene_item*> load(QFileInfo fileinfo, bool& ok, bool add_to_scene=true) override{

    // Open file
    std::ifstream ifs(fileinfo.filePath().toUtf8());
    if(!ifs) {
      std::cerr << "Error! Cannot open file " << (const char*)fileinfo.filePath().toUtf8() << std::endl;
      ok = false;
      return QList<CGAL::Three::Scene_item*>();
    }
    Scene_triangulation_3_item* new_item = new Scene_triangulation_3_item();
    T3& tr = new_item->triangulation();

    if(fileinfo.absoluteFilePath().endsWith(".binary.cgal"))
      CGAL::IO::set_binary_mode(ifs);

    std::size_t n = 0;
    int d = 0;
    if(CGAL::IO::is_ascii(ifs)) {
      ifs >> d >> n;
    } else {
      CGAL::read(ifs, d);
      CGAL::read(ifs, n);
    }

    std::vector<T3::Vertex_handle> V;
    if(!ifs || d > 3 || d < -2 || n >= V.max_size()) {
      ifs.setstate(std::ios_base::failbit);
    } else {
      tr.tds().cells().clear();
      tr.tds().set_dimension(d);
      V.resize(n + 1);
      V[0] = tr.infinite_vertex();
      for(std::size_t i = 1; i <= n && ifs; ++i) {
        V[i] = tr.tds().create_vertex();
        ifs >> *V[i];
      }
      if(ifs) {
        std::vector<T3::Cell_handle> C;
        std::size_t m = 0;
        tr.tds().read_cells(ifs, V, m, C);
        for(std::size_t j = 0; j < m && ifs; ++j) {
          ifs >> *(C[j]);
        }
      }
    }

    if(ifs.fail() || !tr.tds().is_valid(false)) {
      delete new_item;
      std::cerr << "Error! Cannot open file " << (const char*)fileinfo.filePath().toUtf8() << std::endl;
      ok = false;
      return QList<CGAL::Three::Scene_item*>();
    }
    new_item->setName(fileinfo.fileName());
    new_item->resetCutPlane();
    new_item->triangulation_changed();
    new_item->changed();
    new_item->invalidateOpenGLBuffers();
    if (new_item->has_inverted_cells())
    {
      CGAL::Three::Three::warning(
        QObject::tr("The loaded triangulation \"%1\" contains %2 inverted or degenerate cell(s). "
                    "Operations requiring positively oriented cells are disabled.")
          .arg(new_item->name())
          .arg(new_item->number_of_inverted_cells()));
    }
    if(add_to_scene)
      CGAL::Three::Three::scene()->addItem(new_item);
    ok = true;
    return QList<CGAL::Three::Scene_item*>()<<new_item;
  }


  bool canSave(const CGAL::Three::Scene_item* item)override
  {
    return qobject_cast<const Scene_triangulation_3_item*>(item);
  }

  bool save(QFileInfo fileinfo, QList<Scene_item *> &items)override{
    for(int id : CGAL::Three::Three::scene()->selectionIndices())
    {
      Scene_item* item = CGAL::Three::Three::scene()->item(id);
      const Scene_triangulation_3_item* t3_item = qobject_cast<const Scene_triangulation_3_item*>(item);
      if (!t3_item)
      {
        continue;
      }

      QString path = fileinfo.absoluteFilePath();

      std::ofstream out(fileinfo.filePath().toUtf8());
      if(path.endsWith(".binary.cgal"))
      {
        CGAL::IO::set_binary_mode(out);
      }
      else
      {
        CGAL::IO::set_ascii_mode(out);
      }
      out << t3_item->triangulation();
      if( out.fail())
        return false;
      else
      {
        items.pop_front();
        return true;
      }
    }
    return false;
  }

};

#include "triangulation_3_io_plugin.moc"
