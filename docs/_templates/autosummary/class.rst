{{ objname | escape | underline }}

.. currentmodule:: {{ module }}

.. autoclass:: {{ objname }}
   :show-inheritance:

{%- set methods = methods | reject("equalto", "__init__") | list %}
{%- set order = method_order.get(objname, []) | select("in", methods) | list %}
{%- set methods = order + (methods | reject("in", order) | list) %}
{% if attributes %}
   .. rubric:: Attributes Summary

   .. autosummary::
{% for item in attributes %}
      ~{{ name }}.{{ item }}
{%- endfor %}
{% endif %}
{% if methods %}
   .. rubric:: Methods Summary

   .. autosummary::
{% for item in methods %}
      ~{{ name }}.{{ item }}
{%- endfor %}
{% endif %}
{% if attributes %}
   .. rubric:: Attributes Documentation
{% for item in attributes %}
   .. autoattribute:: {{ item }}
{%- endfor %}
{% endif %}
{% if methods %}
   .. rubric:: Methods Documentation
{% for item in methods %}
   .. automethod:: {{ item }}
{%- endfor %}
{% endif %}
