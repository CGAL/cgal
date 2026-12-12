#include <CGAL/Three/CGAL_Lab_plugin_helper.h>
#include "Scene_surface_mesh_item.h"

#include <QAction>
#include <QMainWindow>

class External_test_plugin
  : public QObject
  , public CGAL::Three::CGAL_Lab_plugin_helper
{
  Q_OBJECT
  Q_INTERFACES(CGAL::Three::CGAL_Lab_plugin_interface)
  Q_PLUGIN_METADATA(IID "com.geometryfactory.CGALLab.PluginInterface/1.0")

public:
  void init(QMainWindow* mainWindow,
            CGAL::Three::Scene_interface* scene_interface,
            Messages_interface*) override
  {
    this->mw = mainWindow;
    this->scene = scene_interface;
  }

  bool applicable(QAction*) const override
  {
    return qobject_cast<Scene_surface_mesh_item*>(
             scene->item(scene->mainSelectionIndex())) != nullptr;
  }

  QList<QAction*> actions() const override { return {}; }
};

#include "External_test_plugin.moc"
