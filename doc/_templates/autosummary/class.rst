{{ objname | escape | underline }}

.. currentmodule:: {{ module }}

.. autoclass:: {{ objname }}
{%- if objname not in ["CATHY", "DA"] %}
   :members:
{%- endif %}

.. minigallery:: {{ fullname }}
   :add-heading: Examples using ``{{ objname }}``
   :heading-level: -
